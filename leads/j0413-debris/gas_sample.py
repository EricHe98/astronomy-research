"""SDSS-V gas disk search parent. Join published metadata only, never an emission measure."""

import gzip
import hashlib
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]
C = Path(os.environ.get("J0413_CACHE", ROOT / "data/cache"))
D = C / "wd-debris" / "gas"
D.mkdir(exist_ok=True, parents=True)
GF = "https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/gaiaedr3_wd_main.fits.gz"
BASE = "dr20/spectro/astra/0.8.1/"
MASK = "dr20/spectro/boss/redux/v6_2_1/summary/masks/"
SDSS = (
    "https://data.sdss.org/sas/",
    "https://dr20.sdss.org/sas/",
    "https://dev-mirror.sdss.org/sas/",
)
# Gentile Fusillo et al. 2021, Table 3, identified by coordinates against MWDD.
STANDARDS = {
    "0006+2858": 2860923998433585664,
    "0147+2339": 291057843317534464,
    "0234-0406": 2489275328645218560,
    "0347+1624": 43629828277884160,
    "0510+2315": 3415788525598117248,
    "0529-3401": 4823042355496728832,
    "0611-6931": 5279484614703730944,
    "0644-0352": 3105360521513256832,
    "0738+1835": 671450448046315520,
    "0845+2257": 689352219629097856,
    "0846+5703": 1037258898615762048,
    "0959-0200": 3829599892897720832,
    "1043+0855": 3869060540584643328,
    "1228+1040": 3904415787947492096,
    "1352-2320": 6287259310145684608,
    "1617+1620": 4465269178854732160,
    "1622+5840": 1623866184737702912,
    "1930-5028": 6646693887514073984,
    "2100+2122": 1837948790953103232,
    "2133+2428": 1797494081674032512,
    "2212-1352": 2600209141285265280,
}
# Manser et al. 2020 Appendix A, including the off state.
LEGACY = {
    "0738+1835": ["2054-53431-0346", "2890-54495-0354"],
    "0845+2257": ["1931-53358-0081"],
    "1043+0855": ["1240-52734-0037", "5349-55929-0852"],
    "1228+1040": ["1231-52725-0617"],
    "1617+1620": ["2198-53918-0541", "2177-54557-0107"],
}


def sha(f):
    with f.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def fetch(f, urls, size, checksum):
    if not f.is_file():
        part = f.with_suffix(".part")
        for i in range(10):
            start = part.stat().st_size if part.is_file() else 0
            if start == size:
                break
            try:
                with requests.get(
                    urls[i % len(urls)],
                    headers={"Range": f"bytes={start}-", "Accept-Encoding": "identity"},
                    stream=True,
                    timeout=(42, 120),
                ) as r:
                    r.raise_for_status()
                    if r.status_code == 206:
                        assert r.headers["Content-Range"] == f"bytes {start}-{size - 1}/{size}"
                    elif r.status_code == 200:
                        start = 0
                    else:
                        raise ValueError
                    with part.open("ab" if start else "wb") as w:
                        for b in r.iter_content(262144):
                            if not w.tell():
                                assert b.startswith((b"\x1f\x8b", b"SIMPLE"))
                            w.write(b)
            except (OSError, ValueError, AssertionError):
                time.sleep(min(45, 5 + i * 5))
        assert part.stat().st_size == size and sha(part) == checksum
        part.replace(f)
    assert f.stat().st_size == size and sha(f) == checksum
    return f


def read_rows(path, cols):
    """Stream the first table, skipping the FITS-plus primary XML if present."""
    with gzip.open(path, "rb") as h:
        p = fits.Header.fromfile(h)
        h.seek(h.tell() + ((p.data_size + 2879) // 2880) * 2880)
        hdr = fits.Header.fromfile(h)
        columns = [
            fits.Column(name=hdr["TTYPE" + str(i)], format=hdr["TFORM" + str(i)])
            for i in range(1, hdr["TFIELDS"] + 1)
        ]
        fmt = fits.ColDefs(columns).dtype.newbyteorder(">")
        assert fmt.itemsize == hdr["NAXIS1"]
        for i in range(1, hdr["TFIELDS"] + 1):
            if hdr["TTYPE" + str(i)] in cols:
                assert hdr.get("TSCAL" + str(i), 1) == 1 and hdr.get("TZERO" + str(i), 0) == 0
        for start in range(0, hdr["NAXIS2"], 50000):
            n = min(50000, hdr["NAXIS2"] - start)
            a = np.frombuffer(h.read(n * fmt.itemsize), dtype=fmt, count=n)
            yield pd.DataFrame({k: a[k].astype(a[k].dtype.newbyteorder("=")) for k in cols})


def stars():
    gf = C / "wd-fast/tess/edr3.fits.gz"
    if not gf.exists():
        gf = D / "edr3.fits.gz"
    fetch(gf, [GF], 702860754, "34cec4e27c229c15c459554b2c0170330148c1efcbcd8a7a1c495a29de1ecf6c")
    cols = "source_id ra dec Pwd phot_g_mean_mag bp_rp parallax parallax_error ruwe absG mass_H emass_H logg_H teff_H r_med_geo".split()
    x = pd.concat(read_rows(gf, cols), ignore_index=True)
    assert len(x) == 1280266 and x.source_id.is_unique
    x["known"] = x.source_id.map({v: k for k, v in STANDARDS.items()})
    return x[x.Pwd.ge(0.75) | x.known.notna()].copy()


def metadata():
    name = "astraAllStarSnowWhite-0.8.1.fits.gz"
    path = fetch(
        D / name,
        [u + BASE + "summary/" + name for u in SDSS],
        808290792,
        "a19c7aa645459d83aabe58915693fa95312bd59b9c9559bd4f0459a57b819099",
    )
    x = stars()
    cols = "sdss_id gaia_dr3_source_id telescope snr n_visits n_good_visits min_mjd max_mjd".split()
    chunks = []
    ids = set(x.source_id)
    n = 0
    for a in read_rows(path, cols):
        n += len(a)
        chunks.append(a[a.gaia_dr3_source_id.isin(ids)])
    assert n == 1803883
    y = pd.concat(chunks, ignore_index=True).rename(columns={"gaia_dr3_source_id": "source_id"})
    y["telescope"] = y.telescope.str.decode("ascii").str.strip()
    return y.merge(x, on="source_id", how="left", validate="m:1")


def trace_ids():
    """Veto the full source for a bad blue/red trace on any day, even outside a coadd."""
    name = "spAll_dr20_mask.fits"
    f = fetch(
        D / name,
        [s + MASK + name for s in SDSS[:2]],
        899216640,
        "f9e43959e204122b5fb0c79b7d86d3d685596244ef55dd5c77c90e4c846a2980",
    )
    with fits.open(f, memmap=True) as h:
        a = h[1].data
        ids = a["SDSS_ID"].astype(np.int64)
        bad = a["BadTraceTAB"].astype(bool)
        return np.unique(ids), np.unique(ids[bad])


def choose():
    y = pd.read_parquet(D / "cross.parquet")
    seen, bad = trace_ids()
    ambiguous = (y.groupby("sdss_id").source_id.transform("nunique") != 1) | (
        y.groupby("source_id").sdss_id.transform("nunique") != 1
    )
    good = y.sdss_id.isin(seen) & ~y.sdss_id.isin(bad) & ~ambiguous
    # No prior independent follow-up becomes a fresh discovery. The two object
    # IDs have identical Gaia DR3 and DR4 matches, checked against the cohort.
    prior = [3030668939998214784, 6814442459553310592]
    parent = y.Pwd.ge(0.75) & y.teff_H.between(10000, 35000) & y.snr.ge(8)
    print(
        "rows, eligible stars before flags, ambiguous, absent, trace veto",
        len(y),
        y[parent].source_id.nunique(),
        y.loc[parent & ambiguous, "source_id"].nunique(),
        y.loc[parent & ~y.sdss_id.isin(seen), "source_id"].nunique(),
        y.loc[parent & y.sdss_id.isin(bad), "source_id"].nunique(),
    )
    print("benchmark mask failures", y.loc[y.known.notna() & ~good, "known"].to_list())
    a = y[good & (parent | y.known.notna()) & ~y.source_id.isin(prior)].copy()
    a = a.sort_values(
        ["snr", "sdss_id", "telescope"], ascending=[False, True, True]
    ).drop_duplicates("source_id")
    assert a.sdss_id.is_unique and a.source_id.is_unique
    a["pilot"] = a.known.notna()
    # Proportional systematic sampling in telescope × brightness × S/N order,
    # independent of all line measurements. Hold these stars out of the hunt.
    a["g_bin"] = np.floor(a.phot_g_mean_mag * 2)
    b = a[~a.pilot].sort_values(["telescope", "g_bin", "snr", "sdss_id"])
    assert len(b) >= 200
    index = np.floor((np.arange(200) + 0.5) * len(b) / 200).astype(int)
    a.loc[b.index[index], "pilot"] = True
    a = a.sort_values("source_id").reset_index(drop=True)
    for m in [True, False]:
        z = a[a.pilot.eq(m)]
        sig = hashlib.sha256(
            "\n".join(f"{r.source_id} {r.sdss_id} {r.telescope}" for r in z.itertuples()).encode()
        ).hexdigest()
        print("pilot" if m else "survey", len(z), z.telescope.value_counts().to_dict(), sig)
    a.to_parquet(D / "sample.parquet", index=False)
    return a


def panel(mode):
    assert mode in ["pilot", "survey"]
    a = pd.read_parquet(D / "sample.parquet")
    return a[a.pilot.eq(mode == "pilot")].copy()


if __name__ == "__main__":
    y = metadata()
    print(len(y), y.source_id.nunique(), y.telescope.value_counts().to_dict())
    print(
        y[y.known.notna()][["known", "sdss_id", "telescope", "n_visits", "snr", "phot_g_mean_mag"]]
        .sort_values("known")
        .round(2)
        .to_string(index=False)
    )
    print(
        pd.crosstab(
            pd.cut(y.snr, [-1, 3, 5, 8, 10, 15, 25, 1000]),
            pd.cut(y.teff_H, [0, 9500, 12000, 18000, 30000, 1e6]),
        )
    )
    y.to_parquet(D / "cross.parquet", index=False)
    choose()
