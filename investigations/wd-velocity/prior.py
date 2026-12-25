"""Literature flags. Run only after freezing the velocity scores."""

import io
import json
import os
import re
import sys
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
    "2509.02906.pdf": "1cde71d7aa4a3f001a1738681f2efa694d28463624ffb755fc391bb3f160916f",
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


def adamane():
    """Table 3 of Adamane Pallathadka et al., distinct from the full DR19 VAC."""
    from pypdf import PdfReader

    raw = readurl("https://arxiv.org/pdf/2509.02906", "2509.02906.pdf")
    txt = "\n".join(page.extract_text() for page in PdfReader(io.BytesIO(raw)).pages)
    rows = re.findall(r"(?m)^(\d{18,19}) (J\d{4}[+−-]\d{4}) (\S+)", txt)
    binary = {sid: (name, eta) for sid, name, eta in rows}
    assert len(rows) == len(binary) == 63
    assert binary["3915026861134449664"] == ("J1123+0956", "7.88")
    assert binary["3076962575704962176"] == ("J0831+0013", "37.75")
    return binary


def known(x):
    p = published()
    # A proximity flag needs a proper-motion and identity check. Retain all hits.
    sky = SkyCoord(x.ra, x.dec, unit="deg")
    i, j, sep, _ = search_around_sky(sky, SkyCoord(p.ra, p.dec, unit="deg"), 10 * u.arcsec)
    r = p.iloc[j].copy()
    r["tag"] = x.tag.to_numpy()[i]
    r["sep_arcsec"] = sep.arcsec
    # Match the authors' full, integer Gaia DR3 identifiers, not rounded names.
    table = adamane()
    matches = []
    for row in x.itertuples():
        if str(row.source_id) in table:
            name, eta = table[str(row.source_id)]
            matches.append(
                dict(
                    name=name,
                    ra=row.ra,
                    dec=row.dec,
                    minutes=None,
                    ref="Adamane Pallathadka et al. Table 3, Gaia ID, eta=" + eta,
                    tag=row.tag,
                    sep_arcsec=None,
                )
            )
    return pd.concat([r, pd.DataFrame(matches)], ignore_index=True)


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


# Extension: repeat coverage
def overlap():
    """Independent coverage check by DR3 identifier, never match DR2 as DR3."""
    import numpy as np
    import pandas as pd
    from archive import sha, tag
    from follow import Z
    from metadata import inputs

    main = Z / "DESI_DR1_catalogue_1.0.csv.gz"
    if not main.exists():
        req = requests.get(
            "https://zenodo.org/records/23453342/files/" + main.name + "?download=1", timeout=120
        )
        req.raise_for_status()
        main.write_bytes(req.content)
    assert sha(main) == "b86d315dcee214d0fd49ecf1012f46e52306144a64da8baf079390b87403eaa5"
    a = pd.read_csv(
        main,
        usecols=[
            "WDJname",
            "designation",
            "specType",
            "model",
            "nExposures",
            "fluxContamination_DESI",
        ],
    )
    a = a[a.designation.str.startswith("Gaia DR3 ")].copy()
    a["source_id"] = a.designation.str.split().str[-1].astype("int64")
    assert a.source_id.is_unique
    ex = Path(os.environ.get("WD_METADATA", P)) / "wd-fast/spectra/DESI_DR1_exposures_1.0.csv.gz"
    e = pd.read_csv(ex, usecols=["NIGHT", "WDJname", "EXPOSURE", "EXPTIME", "SN_B"])
    sizes = e.groupby("WDJname").agg(
        nd=("EXPOSURE", "nunique"), nn=("NIGHT", "nunique"), sn=("SN_B", "median")
    )
    x = a.merge(sizes, on="WDJname", validate="1:1")
    s, m, fields = inputs()
    base = s.merge(x, on="source_id")
    print("matched distinct", base.source_id.nunique())
    with fits.open(fields) as h:
        t = h[1].data
        f = pd.DataFrame({k: np.asarray(t[k], int) for k in ["FIELD", "MJD", "NEXP_B1", "NEXP_B2"]})
        f["telescope"] = [str(k).lower().strip() for k in t["OBSERVATORY"]]
        f["telescope"] = f["telescope"] + "25m"
        f["slots"] = f.NEXP_B1 + f.NEXP_B2
    sel = base[(base.nd >= 3) & (base.nn >= 2) & (base.nExposures == base.nd) & (base.model == "H")]
    q = sel.merge(
        m[m.BadTraceTAB == 0].merge(f, on=["FIELD", "MJD"]),
        left_on=["sdss_id", "telescope"],
        right_on=["SDSS_ID", "telescope"],
    )
    q["tag"] = q.source_id.map(tag)
    q["ns"] = q.groupby("tag").slots.transform("sum")
    q = q[(q.ns >= 3) & (q.ns + q.nd >= 10)].sort_values(["tag", "MJD", "FIELD"])
    assert q.FILE.is_unique
    q.to_parquet(P / "overlap.parquet", index=False)
    print(
        "potentially eligible",
        q.source_id.nunique(),
        "files",
        len(q),
        "missing",
        sum(not (P / "spectra" / f).exists() for f in q.FILE),
    )
    print(q.drop_duplicates("tag").specType.value_counts().head(10))
    return q


def wider_download():
    from concurrent.futures import ThreadPoolExecutor, as_completed

    from archive import P, fetch

    q = pd.read_parquet(P / "overlap.parquet")
    done = {}
    failures = []
    with ThreadPoolExecutor(6) as pool:
        jobs = {pool.submit(fetch, k): k for k in q.FILE}
        for job in as_completed(jobs):
            k = jobs[job]
            try:
                done[k] = job.result()
            except Exception as e:
                print("failed", k, str(e)[:80], flush=True)
                failures.append(k)
            if len(done) % 400 == 0:
                print("complete", len(done), flush=True)
    (P / "overlap.tsv").write_text(
        "".join(f"{k}\t{done[k]}\n" for k in sorted(done)), encoding="ascii", newline="\n"
    )
    print("total", len(done), "failures", len(failures), flush=True)
    assert not failures


def wider_measure():
    from concurrent.futures import ProcessPoolExecutor
    from types import SimpleNamespace

    from archive import P, S
    from velocities import reduce_one

    data = pd.read_parquet(P / "overlap.parquet")
    if "stream" not in sys.argv:
        assert all((S / k).exists() for k in data.FILE)
    f = P / "wider.csv"
    with ProcessPoolExecutor(4) as pool:
        rows = []
        for i, v in enumerate(
            pool.map(
                reduce_one, [SimpleNamespace(**r) for r in data.to_dict("records")], chunksize=4
            )
        ):
            rows.extend(v)
            if (i + 1) % 500 == 0:
                print("measured", i + 1, flush=True)
    assert set(r["file"] for r in rows) == set(data.FILE)
    pd.DataFrame(rows).to_csv(f, index=False, lineterminator="\n", float_format="%.11f")
    wider_rank()


def wider_rank():
    from archive import sha
    from scipy.stats import chi2
    from timing import screen, valid

    data = pd.read_parquet(P / "overlap.parquet")
    f = P / "wider.csv"
    velocities = pd.read_csv(f)
    assert set(velocities.file) == set(data.FILE)

    def variability(d, col):
        z = d[col].to_numpy()
        if not np.isfinite(z).all():
            return 0.0
        err = d.err.to_numpy()
        if col == "omit0":
            err = 1 / np.sqrt(np.sum(d[["e1", "e2", "e3"]].to_numpy() ** -2, axis=1))
        if not np.isfinite(err).all() or np.any(err <= 0):
            return 0.0
        w = (err**2 + 15**2) ** -1
        return -np.log10(
            max(1e-300, chi2.sf(np.sum(w * (z - np.average(z, weights=w)) ** 2), len(z) - 1))
        )

    review = []
    for key, d in velocities.groupby("tag"):
        v = valid(d)
        if len(v) < 3:
            continue
        a = screen(d, 1)
        if a["good"] + data.loc[data.tag == key, "nd"].iloc[0] < 10:
            continue
        eta = variability(v, "v")
        # Omit H-alpha as a consistency screen only, not an independent p-value.
        blue = variability(v, "omit0")
        review.append(dict(tag=key, eta=eta, blue_check=blue, span=v.v.max() - v.v.min(), **a))
    tab = pd.DataFrame(review).merge(data.drop_duplicates("tag"), on="tag", validate="1:1")
    tab = tab.sort_values(["alert", "eta"], ascending=False)
    tab.to_csv(P / "wider_rank.csv", index=False, lineterminator="\n")
    print(
        "inspected",
        len(data),
        "files",
        len(velocities),
        "spectra",
        velocities.good.sum(),
        "good",
        len(tab),
        "stars",
        tab.alert.sum(),
        "alerts",
    )
    print("frozen", sha(f), sha(P / "wider_rank.csv"))


def wider_review():
    """Unseal published DESI RVs after the Sloan-only ranking. No new period claim."""
    import json

    from archive import sha
    from desi import desi
    from follow import Z
    from scipy.stats import chi2
    from timing import valid

    desi()  # verify published hashes
    D = Path(os.environ.get("WD_METADATA", P)) / "wd-fast/spectra"
    x, v = [
        pd.read_csv(D / f"DESI_DR1_{k}_1.0.csv.gz", low_memory=False) for k in ("exposures", "RVs")
    ]
    v = v.query('model=="H" and fitType=="spectroscopic"')
    a = pd.read_csv(P / "wider_rank.csv")
    rank = a.query("eta>=5 and blue_check>=3")
    sel = rank[rank.source_id != 3076962575704962176].head(4)
    exposures = pd.read_parquet(P / "overlap.parquet")
    data = pd.read_csv(P / "wider.csv")
    # Preserve exactly what was unsealed before the three-line error correction.
    # Reconstruct the earlier score from the same spectra, never reorder it on DESI.
    old_blue = {}
    high_eta = set(a.loc[a.eta >= 5, "tag"])
    for key, block in data.groupby("tag"):
        if key not in high_eta:
            continue
        h = valid(block)
        w = 1 / (h.err.to_numpy() ** 2 + 15**2)
        rv = h.omit0.to_numpy()
        old_blue[key] = -np.log10(
            max(1e-300, chi2.sf(np.sum(w * (rv - np.average(rv, weights=w)) ** 2), len(rv) - 1))
        )
    a["historical_blue"] = a.tag.map(old_blue)
    initial = a.query("eta>=5 and historical_blue>=3")
    original = initial[initial.source_id != 3076962575704962176].head(4)
    assert len(initial) == 7 and len(rank) == 4
    reviewed = pd.concat([original, sel]).drop_duplicates("tag")
    old = pd.read_csv(P / "hunt_measured.csv")
    manifest = dict(
        line.rstrip().split("\t") for line in (P / "overlap.tsv").read_text().splitlines()
    )
    assert set(manifest) == set(exposures.FILE)
    assert all(sha(P / "spectra" / k) == d for k, d in manifest.items())
    summary = dict(
        parent_matched=exposures.source_id.nunique(),
        in_original=exposures[exposures.tag.isin(old.tag)].source_id.nunique(),
        eligible=len(a),
        eligible_in_original=int(a.tag.isin(old.tag).sum()),
        alerts=int(a.alert.sum()),
        eligible_slow=len(rank),
        historical_secondary=initial.WDJname.tolist(),
        historical_review=original.WDJname.tolist(),
        corrected_secondary=rank.WDJname.tolist(),
        corrected_review=sel.WDJname.tolist(),
        historical_blue={r.WDJname: r.historical_blue for r in initial.itertuples()},
        measured=len(data),
        files=len(exposures),
        accepted=int(data.good.sum()),
        manifest=sha(P / "overlap.tsv"),
        velocities=sha(P / "wider.csv"),
        rank=sha(P / "wider_rank.csv"),
        prior=json.loads(known(a).to_json(orient="records", double_precision=14)),
        table3_sha256=DIGEST["2509.02906.pdf"],
        screen=a[a.alert | a.tag.isin(rank.tag) | a.tag.isin(initial.tag)][
            ["WDJname", "source_id", "alert", "eta", "blue_check", "swing", "good", "nd", "nn"]
        ].to_dict("records"),
        check={},
    )

    def score(rv, err):
        w = 1 / (err**2 + 15**2)
        c = float(np.sum(w * (rv - np.average(rv, weights=w)) ** 2))
        return dict(chi=c, df=len(rv) - 1, p=float(chi2.sf(c, len(rv) - 1)))

    for r in reviewed.itertuples():
        a1 = valid(data[data.tag == r.tag])
        q = x[x.WDJname == r.WDJname].merge(v[v.WDJname == r.WDJname], validate="1:1")
        assert q.TARGETID.nunique() == 1 and q.EXPOSURE.is_unique
        blue, eb, red, er = [q[k].to_numpy() for k in ("RV_B", "RV_B_error", "RV_R", "RV_R_error")]
        assert np.all(np.isfinite(blue + red + eb + er) & (eb > 0) & (er > 0))
        w = eb**-2 / (eb**-2 + er**-2)
        rv = blue * w + red * (1 - w)
        err = np.maximum(1 / np.sqrt(eb**-2 + er**-2), abs(blue - red) * 0.5)
        loo = [score(d.v, d.err)["p"] for j in a1.index for d in [a1.drop(index=j)]]
        summary["check"][r.WDJname] = dict(
            ID=int(q.TARGETID.iloc[0]),
            n=len(q),
            nights=q.NIGHT.nunique(),
            blue=score(blue, eb),
            red=score(red, er),
            both=score(rv, err),
            max_mask_fraction=q[["fractionMasked_B", "fractionMasked_R"]].to_numpy().max(),
            max_arm_z=np.max(abs(blue - red) / np.hypot(eb, er)),
            median_error=np.median(err),
            Sloan_worst_deletion=max(loo),
        )
    print({k: v for k, v in summary.items() if k not in ["screen", "check"]})
    print(summary["check"])
    (Z / "wider_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 1:
        prior()
    if "overlap" in sys.argv:
        overlap()
    if "download" in sys.argv:
        wider_download()
    if "measure" in sys.argv:
        wider_measure()

    if "rank" in sys.argv:
        wider_rank()
    if "review" in sys.argv:
        wider_review()
