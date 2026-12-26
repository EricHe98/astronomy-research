"""Prior identifications of all Ca candidates and same-plate controls."""

import gzip
import io
import json

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from gas_results import result
from gas_sample import C, D


def tap(sql, name):
    f = D / (name + ".csv")
    if not f.exists():
        for site in ["simbad.idia.ac.za", "simbad.harvard.edu", "simbad.cds.unistra.fr"]:
            try:
                r = requests.get(
                    "https://" + site + "/simbad/sim-tap/sync",
                    params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
                    timeout=(22, 150),
                )
                r.raise_for_status()
                q = pd.read_csv(io.BytesIO(r.content), dtype=str)
                if len(q.columns) < 2:
                    raise ValueError("invalid query response")
                f.write_bytes(r.content)
                break
            except (OSError, ValueError) as e:
                print(site, str(e)[:110], flush=True)
    return pd.read_csv(f, dtype=str)


def prior(z):
    ids = ",".join("'Gaia DR3 " + str(k) + "'" for k in z.source_id)
    t = tap(
        "SELECT TOP 100 id,main_id,otype,nbref,ra,dec FROM ident JOIN basic ON oid=oidref WHERE id IN ("
        + ids
        + ")",
        "simbad_ids",
    )
    print("SIMBAD", len(t))
    bib = tap(
        "select top 10000 i.id,r.bibcode,r.title from ident as i join has_ref as h on i.oidref=h.oidref join ref as r on h.oidbibref=r.oidbib where i.id in ("
        + ids
        + ")",
        "simbad_refs",
    )
    assert len(bib) < 10000
    sky = " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.9f},{r.dec:.9f},0.0015))"
        for r in z.itertuples()
    )
    v = tap("select top 512 main_id,otype,nbref,ra,dec from basic where " + sky, "simbad_cone")
    print("cone", len(v), "citations", len(bib))
    # Optional cross-reference only. The hunt and recovery statistics never use this catalogue.
    file = C / "wd-eclipses/prior/mwdd.json.gz"
    rows = json.loads(gzip.decompress(file.read_bytes()))["data"] if file.exists() else []
    names = {r.get("gaiaedr3"): r for r in rows}
    for r in z.itertuples():
        k = "Gaia DR3 " + str(r.source_id)
        a = t[t.id == k]
        b = bib[bib.id == k]
        p = names.get(str(r.source_id), {})
        print(
            r.tag[:4],
            p.get("wdid"),
            p.get("spectype"),
            a.main_id.to_list(),
            a.otype.to_list(),
            len(b),
        )
        sel = b[
            b.title.str.contains(
                "debris|gaseous|metal.pollut|planetary remnant|planetary system|cataclysmic|dusty|infrared excess|polluted white dwarf|emission.line white",
                case=False,
                na=False,
            )
        ]
        for ref in sel.itertuples():
            print(" ", ref.bibcode, ref.title[:89])


def peers(t, z):
    with fits.open(D / "spAll_dr20_mask.fits") as h:
        a = h[1].data
        use = np.isin(a["SDSS_ID"].astype(np.int64), t.sdss_id.to_numpy(np.int64))
        q = pd.DataFrame(
            {k: a[k][use].astype(np.int64) for k in ["SDSS_ID", "FIELD", "MJD"]}
        ).drop_duplicates()
    q = q.rename(columns={"SDSS_ID": "sdss_id"})
    v = q.merge(t[["sdss_id", "tag", "score", "flag", "snr"]], on="sdss_id", validate="m:1")
    links = v[v.flag][["tag", "FIELD", "MJD"]].merge(v, on=["FIELD", "MJD"], suffixes=("_star", ""))
    links = links[links.tag != links.tag_star]
    links.to_csv(D / "same_field.csv", index=False)
    for r in z.itertuples():
        w = links[links.tag_star == r.tag].drop_duplicates("tag")
        print(r.tag[:4], len(w), w.flag.sum(), round(w.score.max(), 2))


if __name__ == "__main__":
    t = result("survey")
    z = t[t.flag].sort_values("score", ascending=False)
    peers(t, z)
    prior(z)
