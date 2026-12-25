"""Literature flags. Run only after freezing the velocity scores."""

import io
import json
import os
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from archive import P
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.io import fits
from astropy.table import Table

CACHE = Path(os.environ.get("WD_METADATA", P)) / "wd-eclipses"
here = CACHE / "prior"
here.mkdir(exist_ok=True, parents=True)


def readurl(url, name):
    path = here / name
    if not path.exists():
        u = requests.get(url, timeout=(15, 60))
        u.raise_for_status()
        path.write_bytes(u.content)
    buf = path.read_bytes()
    assert sha256(buf).hexdigest() == DIGEST[name], name + " changed, verify release"
    return buf


DIGEST = {
    "table1_catalog_147.csv": "a989d1416de162afb35102376dc6c76da365e7fea457952a5dadfbe046a682f2",
    "tableS_reference_known_209.csv": "d1c9c4cfd5f78b48d9f57cc463725dd58876ef6ce6944f55f9a6c12d857873b9",
    "dwd.csv": "e65aed9ce6d86f1a67ea9f61a9f028d1ae0322c644536494a4f32eb1387acb7c",
    "ucb.fits": "2b11c042119bf0ed8a0d257ee07fe35488ff5ebe96462ee4797aae30929b96e3",
    "vR.js": "584fc883e32d72fcc3024b7f3ee881069c7db00cbd6d2d43b6bc2143069b3f7e",
}


def published():
    # Munday et al. 2024, maintained 2026-12-18 edition.
    raw = readurl(
        "https://raw.githubusercontent.com/JamesMunday98/CloseDWDbinaries/71f9ad1bd5e0e8d8bd02a218c018d0665a87545b/CloseDoubleWhiteDwarfs_20261218.csv",
        "dwd.csv",
    )
    m = pd.read_csv(io.BytesIO(raw))
    assert list(m.loc[m.RA.isna(), "Unique ID"]) == ["LB 11146"]  # 130 d, no coordinates
    m = m.dropna(subset=["RA", "Dec"])
    coord = SkyCoord(
        m.RA.str.strip().tolist(),
        m.Dec.str.replace("−", "-").str.strip().tolist(),
        unit=(u.hourangle, u.deg),
    )
    a = pd.DataFrame(
        dict(
            name=m["Unique ID"],
            ra=coord.ra.deg,
            dec=coord.dec.deg,
            minutes=pd.to_numeric(m["Period (min)"], errors="coerce"),
            ref="CloseDWD",
        )
    )
    raw = readurl(
        "https://zenodo.org/records/18842123/files/amcvn_catalogue.fits?download=1", "ucb.fits"
    )
    t = Table.read(io.BytesIO(raw), format="fits")[["Name", "RA", "Dec", "Period"]].to_pandas()
    b = pd.DataFrame(dict(name=t.Name, ra=t.RA, dec=t.Dec, minutes=t.Period, ref="UCB"))
    js = readurl("https://janvanroestel.github.io/eclipsingWD-explorer/data.js", "vR.js")
    v = json.loads(js.decode().split("const SAMPLE_DATA = ")[1].split(";")[0])
    c = pd.DataFrame(
        dict(
            name=v["ztfname"],
            ra=v["ra"],
            dec=v["dec"],
            minutes=np.asarray(v["period"], float) * 1440,
            ref="WD+RD",
        )
    )

    def lin(fname):
        return pd.read_csv(
            io.BytesIO(
                readurl("https://zenodo.org/records/21980866/files/" + fname + "?download=1", fname)
            )
        )

    k = lin("table1_catalog_147.csv")
    d = pd.DataFrame(
        dict(
            name=k.ztf_name,
            ra=k.ra_deg,
            dec=k.dec_deg,
            minutes=k.p_ref_min,
            ref="Lin photometric period",
        )
    )
    k = lin("tableS_reference_known_209.csv")
    e = pd.DataFrame(dict(name=k.name, ra=k.RA, dec=k.DEC, minutes=np.nan, ref="Lin comparison"))
    return pd.concat([a, b, c, d, e], ignore_index=True).dropna(subset=["ra", "dec"])


def known(x):
    p = published()
    # A proximity flag needs a proper-motion and identity check. Retain all hits.
    sky = SkyCoord(x.ra, x.dec, unit="deg")
    i, j, sep, _ = search_around_sky(sky, SkyCoord(p.ra, p.dec, unit="deg"), 10 * u.arcsec)
    r = p.iloc[j].copy()
    r["tag"] = x.tag.to_numpy()[i]
    r["sep_arcsec"] = sep.arcsec
    return r


def prior():
    x = pd.read_csv(P / "outcomes.csv", dtype={"source_id": str, "sdss_id": str, "tag": str})
    p = known(x)
    src = Path(os.environ.get("WD_METADATA", P)) / "wd-fast" / "sloan" / "sloan.fits"
    src.parent.mkdir(parents=True, exist_ok=True)
    if not src.is_file():
        r = requests.get(
            "https://data.sdss.org/sas/dr20/vac/mwm/white-dwarf/da_white_dwarf_binaries/1.0.1/DA_DWD_DR19-1.0.1.fits",
            timeout=80,
        )
        r.raise_for_status()
        src.write_bytes(r.content)
    assert (
        sha256(src.read_bytes()).hexdigest()
        == "9e631ab4039e03ba24cee44f42c356c93c0703ad43079dd9e58220bf28685941"
    )
    with fits.open(src) as h:
        t = h[1].data
        v = pd.DataFrame(
            {
                "source_id": np.asarray(t["gaia_dr3_id"]).astype(str),
                "eta": np.asarray(t["eta"]).astype(float),
            }
        )
    x = x.merge(v, on="source_id", how="left", validate="1:1")
    z = x.merge(p, on="tag", how="left", suffixes=["", "_prior"])
    z.to_csv(P / "priority.csv", index=False, lineterminator="\n")
    print("represented in DR19 RV summary", x.eta.notna().sum(), "known matches", p.tag.nunique())
    cols = "source_id tag ra dec phot_g_mean_mag mass_H good swing score reverse name minutes ref sep_arcsec eta".split()
    print(z[z.alert].reindex(columns=cols).round(5).to_string(index=False))
    print("published subhour or tentative photometric matches")
    print(
        z[z.minutes.lt(60)]
        .reindex(columns=["source_id", "name", "ref", "minutes", "sep_arcsec", "good", "alert"])
        .to_string(index=False)
    )


if __name__ == "__main__":
    prior()
