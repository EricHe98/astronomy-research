"""Source-level provenance. Keep catalogues out of Git and report positive controls."""

import gzip
import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urljoin

import numpy as np
import pandas as pd
import requests
from archive65 import POS, SID, P, Z, sha
from astropy.coordinates import SkyCoord
from astropy.io import fits
from bs4 import BeautifulSoup

D = P / "priority26"
D.mkdir(exist_ok=True, parents=True)
SDSS = 74637484
CTRL = 74343343
CONTROL_GAIA = 3076962575704962176
SAS = "https://data.sdss.org/sas/"
VAC = "dr20/vac/mwm/white-dwarf/"
A19 = "dr19/spectro/astra/0.6.0/summary/"
urls = {
    "DA_DWD_DR19-1.0.1.fits": SAS + VAC + "da_white_dwarf_binaries/1.0.1/DA_DWD_DR19-1.0.1.fits",
    "SnowWhite19.fits.gz": SAS + A19 + "astraAllVisitSnowWhite-0.6.0.fits.gz",
    "starSnowWhite19.fits.gz": SAS + A19 + "astraAllStarSnowWhite-0.6.0.fits.gz",
    "Corv19.fits.gz": SAS + A19 + "astraAllVisitCorv-0.6.0.fits.gz",
    "LineForest19.fits.gz": SAS + A19 + "astraAllVisitLineForest-0.6.0.fits.gz",
    "mwmVisit.fits": SAS
    + "dr20/spectro/astra/0.8.1/spectra/visit/74/84/mwmVisit-0.8.1-74637484.fits",
    "WDMS_EBs.csv": "https://raw.githubusercontent.com/cheyanneshariat/pcebs/9c128ef5536824ec4752cf6a98dc03f48a5d0710/WDMS_EBs.csv",
    "DESI_DR1_catalogue_1.0.csv.gz": "https://zenodo.org/records/23453342/files/DESI_DR1_catalogue_1.0.csv.gz?download=1",
}
C = Path(os.environ.get("WD_METADATA", P))
L = C / "wd-eclipses/prior"
prior = {
    "dwd.csv": "https://raw.githubusercontent.com/JamesMunday98/CloseDWDbinaries/71f9ad1bd5e0e8d8bd02a218c018d0665a87545b/CloseDoubleWhiteDwarfs_20261218.csv",
    "ucb.fits": "https://zenodo.org/records/18842123/files/amcvn_catalogue.fits?download=1",
    "vR.js": "https://janvanroestel.github.io/eclipsingWD-explorer/data.js",
    "table1_catalog_147.csv": "https://zenodo.org/records/21980866/files/table1_catalog_147.csv?download=1",
    "tableS_reference_known_209.csv": "https://zenodo.org/records/21980866/files/tableS_reference_known_209.csv?download=1",
}
urls.update(prior)


def fetch(name):
    loc = Z / name if name.startswith("DESI") else D / name
    if name in prior and (L / name).exists():
        loc = L / name
    if not loc.exists():
        r = requests.get(urls[name], timeout=(20, 180))
        r.raise_for_status()
        assert not b"html" in r.content[:50].lower()
        loc.write_bytes(r.content)
    return loc


def catalogs():
    with ThreadPoolExecutor(3) as pool:
        names = [
            k
            for k in urls
            if k not in ("SDSSV_DA_df.fits", "eSDSS_DA_df.fits", "eROSITA_CVs_in_SDSS-1.0.0.fits")
        ]
        files = dict(zip(names, pool.map(fetch, names)))
    report = {"sources": {k: dict(url=urls[k], sha=sha(f)) for k, f in files.items()}}
    for name in [
        "SnowWhite19.fits.gz",
        "starSnowWhite19.fits.gz",
        "Corv19.fits.gz",
        "LineForest19.fits.gz",
        "mwmVisit.fits",
        "DA_DWD_DR19-1.0.1.fits",
    ]:
        tables = []
        with fits.open(files[name]) as hd:
            for h in hd[1:]:
                if not h.header["NAXIS2"]:
                    continue
                t = h.data
                if "sdss_id" not in t.names:
                    continue
                ix = t["sdss_id"] == SDSS
                for k in ["gaia_dr3_source_id", "gaia_dr3_id"]:
                    if k in t.names:
                        assert np.array_equal(ix, t[k] == SID)
                        if name.startswith("DA_DWD"):
                            assert np.array_equal(t["sdss_id"] == CTRL, t[k] == CONTROL_GAIA)
                control = t["sdss_id"] == CTRL
                fields = [
                    "mjd",
                    "snr",
                    "classification",
                    "p_da_ms",
                    "xcsao_v_rad",
                    "xcsao_e_v_rad",
                    "xcsao_rxc",
                    "v_rel",
                    "v_rad",
                ]

                def clean(a):
                    if isinstance(a, str):
                        return a.strip()
                    return a.item() if np.isfinite(a) else None

                rows = [{k: clean(a[k]) for k in fields if k in t.names} for a in t[ix]]
                tab = dict(
                    rows=len(t), matches=int(ix.sum()), J0831=int(control.sum()), values=rows
                )
                if name.startswith("DA_DWD") and "RA" in t.names:
                    sep = POS.separation(SkyCoord(t["RA"], t["Dec"], unit="deg")).arcsec
                    tab["within_12arcsec"] = int(np.sum(sep < 12))
                    tab["nearest_arcsec"] = float(np.nanmin(sep))
                    tab["J0831_eta"] = float(t["eta"][control][0])
                tables.append(tab)
        report[name] = tables
    vac = report["DA_DWD_DR19-1.0.1.fits"]
    assert [a["J0831"] for a in vac] == [1, 5]
    assert all(t["matches"] == 0 for t in vac) and vac[0]["within_12arcsec"] == 0
    assert abs(vac[0]["J0831_eta"] - 37.7466) < 0.001
    assert {r["classification"] for r in report["SnowWhite19.fits.gz"][0]["values"]} == {"DA_MS"}
    t = pd.read_csv(files["DESI_DR1_catalogue_1.0.csv.gz"], usecols=["designation"])
    report["DESI_Swan"] = dict(
        N=len(t), matched=int((t.designation == "Gaia DR3 " + str(SID)).sum())
    )
    t = pd.read_csv(files["WDMS_EBs.csv"])
    report["Shariat"] = dict(N=len(t), matched=int((t.source_id == SID).sum()))

    def cone(ra, dec, sex=False):
        sc = SkyCoord(list(ra), list(dec), unit=("hourangle", "deg") if sex else "deg")
        sep = POS.separation(sc).arcsec
        return dict(
            N=len(ra), within_12arcsec=int(np.sum(sep <= 12)), nearest_arcsec=float(np.nanmin(sep))
        )

    t = pd.read_csv(files["dwd.csv"]).dropna(subset=["RA", "Dec"])
    report["Munday"] = cone(t.RA.str.strip(), t.Dec.str.replace("−", "-").str.strip(), True)
    with fits.open(files["ucb.fits"]) as h:
        report["UCB"] = cone(h[1].data["RA"], h[1].data["Dec"])
    q = json.loads(
        files["vR.js"].read_text(encoding="utf8").split("const SAMPLE_DATA = ")[1].split(";")[0]
    )
    report["eclipsing"] = cone(q["ra"], q["dec"])
    t = pd.read_csv(files["table1_catalog_147.csv"])
    report["Lin"] = cone(t.ra_deg, t.dec_deg)
    t = pd.read_csv(files["tableS_reference_known_209.csv"])
    report["Lin_comparison"] = cone(t.RA, t.DEC)
    return report


def papers():
    from pypdf import PdfReader

    keys = [
        "1807.03315",
        "2106.07669",
        "2308.05572",
        "2509.02906",
        "2601.00439",
        "2608.19493",
        "2609.04314",
        "2509.01933",
    ]
    results = {}
    for key in keys:
        f = D / (key + ".pdf")
        if not f.exists():
            r = requests.get("https://arxiv.org/pdf/" + key, timeout=100)
            r.raise_for_status()
            f.write_bytes(r.content)
        txt = "\n".join(p.extract_text() for p in PdfReader(f).pages)
        norm = re.sub(r"[^a-z0-9.]", "", txt.lower())
        terms = [
            str(SID),
            str(SDSS),
            "4478236038",
            "mgabv1222",
            "065759",
            "104.4979",
            "104.4980",
            "0.1300346",
            "187.2515",
        ]
        results[key] = dict(sha=sha(f), matched_terms=[t for t in terms if t in norm])
        if key == "2509.02906":
            ids = set(re.findall(r"(?<!\d)\d{18,19}(?!\d)", txt))
            results[key].update(unique_long_ids=len(ids), J0831=str(CONTROL_GAIA) in ids)
            assert str(CONTROL_GAIA) in ids and len(ids) >= 63
    return results


def online_queries():
    """Refresh live checks only when missing. An unavailable service must never be a null match."""

    def get(name, url, args, headers=None):
        f = D / name
        if not f.exists():
            r = requests.get(url, params=args, headers=headers, timeout=90)
            r.raise_for_status()
            f.write_bytes(r.content)
        return f

    sid = get(
        "names.txt",
        "https://simbad.cfa.harvard.edu/simbad/sim-id",
        {"Ident": f"Gaia DR3 {SID}", "output.format": "ASCII"},
    )
    text = sid.read_text(encoding="utf8")
    assert str(SID) in text and "Bibcodes" in text
    refs = text.split("Bibcodes")[1].split("Measures")[0].strip().splitlines()[1:]
    result = {"simbad": " ".join(refs).split(), "identifier": f"Gaia DR3 {SID}"}
    assert len(result["simbad"]) >= 3
    url = "https://www.montrealwhitedwarfdatabase.org/table.json"
    f = L / "mwdd.json.gz"
    doc = gzip.open(f, "rb").read() if f.exists() else get("mwdd.json", url, {}).read_bytes()
    # Extract one catalogue row, keeping only published identification fields.
    txt = doc.decode("utf8")
    i = txt.index(str(SID))
    a = json.loads(txt[txt.rfind("{", 0, i) : txt.index("}", i) + 1])
    assert str(a["gaiaedr3"]) == str(SID)
    result["MWDD"] = {
        k: a.get(k) for k in ["wdid", "source", "spectype", "number_periods", "nbOpt", "binarity"]
    }
    for table in ["sdss_dr17.specobjall", "desi_dr1.zpix", "desi_edr.zpix"]:
        ra, dec = ("ra", "dec") if "sdss" in table else ("mean_fiber_ra", "mean_fiber_dec")
        sql = f"select * from {table} where {ra} between 104.493 and 104.503 and {dec} between -5.087 and -5.077 limit 20"
        name = (
            table.replace(".", "_") + ".csv"
            if "sdss" in table
            else table.split(".")[0] + "_coords.csv"
        )
        f = get(
            name,
            "https://datalab.noirlab.edu/query/query",
            dict(sql=sql, ofmt="csv", **{"async": "False"}, profile="default"),
            {"X-DL-AuthToken": "anonymous.0.0.anon_access"},
        )
        t = pd.read_csv(f)
        assert ra in t and dec in t
        result[table] = dict(query=sql, count=len(t), hash=sha(f))
    for dr in [11, 12]:
        for mode in ["", "medcas"]:
            name = f"lam{dr}{mode}control.out"
            f = D / name
            ver = "v2.0" if dr == 11 else "v1.0"
            url = f"https://www.lamost.org/dr{dr}/{ver}/" + ("medcas/" if mode else "") + "search"
            if not f.exists():
                s = requests.Session()
                r = s.get(url, timeout=55)
                r.raise_for_status()
                form = BeautifulSoup(r.text, "html.parser").select_one('form[action*="/q"]')
                cols = [
                    k["value"]
                    for k in form.select("[name=showcol]")
                    if k["value"].split(".")[-1]
                    in ["ra", "dec", "obsid", "obsdate", "snrg", "snrr"]
                ]
                params = {
                    "pos.type": "proximity",
                    "pos.radecTextarea": "#ra,dec,sep\n104.4979811,-5.08175495,12\n104.4979811,-5.08175495,300\n332.2022740000,-2.0567670000,120",
                    "pos.defaultRadius": "12",
                    "showcol": cols,
                    "output.fmt": "csv",
                    "output.format": "csv",
                    "output.limit": "150",
                    "format": "csv",
                }
                token = form.select_one("[name=csrf_token]")
                if token:
                    params["csrf_token"] = token["value"]
                r = s.post(urljoin(url, form["action"].strip()), data=params, timeout=100)
                r.raise_for_status()
                f.write_bytes(r.content)
            tab = pd.read_csv(f)
            assert len(tab) > 0 and "dist_arcsec" in tab
            at = np.isclose(tab.input_ra, POS.ra.deg) & np.isclose(tab.input_dec, POS.dec.deg)
            assert np.any((~at) | (tab.dist_arcsec > 12))
            result[name] = dict(
                total_rows=len(tab),
                control_obsid=str(tab.obsid.iloc[0]),
                within_12=int(np.sum(at & (tab.dist_arcsec <= 12))),
                closest_within_300=float(tab.dist_arcsec[at].min()) if at.any() else None,
            )
    for table in ["vari_classifier_result", "vari_eclipsing_binary"]:
        f = D / (table + ".csv")
        query = f"select * from gaiadr4.{table} where source_id={SID}"
        if not f.exists():
            url = "https://gea.esac.esa.int/tap-server/tap/async"
            r = requests.post(
                url,
                data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query, PHASE="RUN"),
                allow_redirects=False,
                timeout=45,
            )
            loc = urljoin(url, r.headers["Location"])
            for _ in range(40):
                time.sleep(5)
                state = requests.get(loc + "/phase", timeout=45).text.strip()
                if state in ["COMPLETED", "ABORTED", "ERROR"]:
                    break
            if state != "COMPLETED":
                raise RuntimeError(state)
            a = requests.get(loc + "/results/result", timeout=60)
            a.raise_for_status()
            f.write_bytes(a.content)
        t = pd.read_csv(f)
        assert "source_id" in t and (t.source_id == SID).all()
        result[table] = dict(
            query=query,
            rows=len(t),
            ECL=float(t.prob_ecl.iloc[0]) if "prob_ecl" in t and len(t) else None,
            sha=sha(f),
        )
    return result


def additional():
    data = {}
    for name in ["SDSSV_DA_df.fits", "eSDSS_DA_df.fits", "eROSITA_CVs_in_SDSS-1.0.0.fits"]:
        urls[name] = (
            SAS
            + VAC
            + ("eROSITA_CVs/" if name.startswith("eROSITA") else "da_white_dwarf_properties/1.0.3/")
            + name
        )
        f = fetch(name)
        with fits.open(f) as h:
            t = h[1].data
            er = name.startswith("eROSITA")
            ix = t["GAIA_DR3_ID" if er else "gaia_dr3_source_id"] == SID
            ra, dec = ("RA_GAIA_DR3", "DEC_GAIA_DR3") if er else ("ra", "dec")
            sep = (
                np.hypot((t[ra] - 104.4979811) * np.cos(POS.dec.radian), t[dec] + 5.08175495) * 3600
            )
            data[name] = dict(
                N=len(t),
                matched=int(np.sum(ix)),
                within12=int(np.sum(sep < 12)),
                sha=sha(f),
                url=urls[name],
            )
    return data


def counterparts():
    """Match published values, ignoring release-service timestamps in the headers."""
    from archive65 import phase
    from photometry import from_helio

    def table(label, cat, key, value):
        url = "https://vizier.idia.ac.za/viz-bin/asu-tsv"
        params = {
            "-source": cat,
            "-c": "104.4979811 -5.08175495",
            "-c.rs": "12",
            "-out.all": "1",
            "-out.max": "30",
        }
        name = f"supp_{label}.tsv"
        urls[name] = requests.Request("GET", url, params=params).prepare().url
        rows = [
            l.split("\t")
            for l in fetch(name).read_text(encoding="utf8").splitlines()
            if l and not l.startswith("#")
        ]
        matches = [
            dict(zip(rows[0], map(str.strip, row), strict=True))
            for row in rows[3:]
            if row[rows[0].index(key)].strip() == value
        ]
        assert len(matches) == 1 and float(matches[0]["_r"]) < 0.6
        return matches[0]

    vin = table("vin", "J/A+A/682/A5", "GaiaDR3", str(SID))
    near = table("tm", "II/246/out", "2MASS", "06575948-0504545")
    vsx = table("vsx", "B/vsx/vsx", "OID", "1540452")
    assert vsx["Name"] == "MGAB-V1222" and vin["SpType"] == "DA"
    url = "https://sites.google.com/view/mgab-astronomy/mgab-v1201-v1250"
    page = D / "mgabcurves.html"
    if not page.exists():
        response = requests.get(url, timeout=60)
        response.raise_for_status()
        page.write_bytes(response.content)
    doc = BeautifulSoup(page.read_bytes(), "html.parser")
    entries = [re.sub(r"\s+", "", section.get_text()) for section in doc.find_all("section")]
    (entry,) = [
        e for e in entries if e.startswith("MGAB-V1222GaiaEDR3position:104.497939-5.081732")
    ]
    assert vsx["Period"].rstrip("0") + "d" in entry
    hjd = np.array([float(vsx["Epoch"]), float(entry.split("HJDepoch:")[1])])
    phi = phase(from_helio(hjd - 2400000.5, POS))
    return dict(
        queries={k: urls[k] for k in ("supp_vin.tsv", "supp_tm.tsv", "supp_vsx.tsv")},
        Vincent={k: vin[k] for k in ("GaiaDR3", "SpType", "PDA", "_r")},
        two_mass={
            k: near[k]
            for k in (
                "2MASS",
                "_r",
                "Jmag",
                "e_Jmag",
                "Hmag",
                "e_Hmag",
                "Kmag",
                "e_Kmag",
                "GLAT",
                "Qflg",
                "Cflg",
                "prox",
            )
        },
        MGAB=url,
        epochs=["VSX", "MGAB"],
        hjd_utc=hjd.tolist(),
        phase=phi.tolist(),
    )


def main():
    d = dict(
        catalogs=catalogs(),
        live=online_queries(),
        supplementary=additional(),
        papers=papers(),
        counterparts=counterparts(),
    )
    (Z / "bibliography.json").write_text(
        json.dumps(d, indent=2, allow_nan=False), encoding="utf8", newline="\n"
    )
    print("Catalogue identities and known-target control passed.")


if __name__ == "__main__":
    main()
