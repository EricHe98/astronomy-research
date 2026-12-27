from pathlib import Path
from astropy.io import fits
import pandas as pd, numpy as np, re, io, os

ROOT = Path(__file__).resolve().parents[2]
C = ROOT / "data/cache/periods"
old = Path(os.getenv("WD_SLOAN", ROOT / "data/cache/rv"))
spectra = Path(os.getenv("WD_DESI", old / "wd-fast/spectra"))


def data():
    from pypdf import PdfReader
    txt = "\n".join(p.extract_text() for p in PdfReader(C / "2509.02906.pdf").pages)
    rows = re.findall(r"(?m)^(\d{18,19}) (J\d{4}[+−-]\d{4}) (\S+)", txt)
    assert len(rows) == 63
    a = {int(s): n.replace("−", "-") for s, n, v in rows}
    j = {}
    for block in (C / "jiang.tsv").read_text().split("#Table")[1:]:
        lines = [
            s
            for s in block.splitlines()
            if s.startswith("recno") or re.match(r"^ *\d+\t", s)
        ]
        j[block.split("tableb")[1][0]] = pd.read_csv(
            io.StringIO("\n".join(lines)), sep="\t"
        )
    x = pd.read_csv(old / "checks/DESI_DR1_catalogue_1.0.csv.gz", low_memory=False)
    x = x.drop_duplicates(["WDJname", "designation"]).copy()
    x["id"] = x.designation.str.extract(r"(\d{15,20})")[0].astype("Int64")
    v = pd.read_csv(spectra / "DESI_DR1_RVs_1.0.csv.gz", low_memory=False).query(
        "fitType=='spectroscopic' and model=='H'"
    )
    exp = pd.read_csv(spectra / "DESI_DR1_exposures_1.0.csv.gz", low_memory=False)
    y = (
        exp.merge(v, how="left")
        .merge(x[["WDJname", "id"]])
        .drop_duplicates(["id", "NIGHT", "EXPOSURE", "FIBER"])
    )

    def t(h):
        return pd.DataFrame(
            {
                n: np.array(h.data[n], dtype=h.data[n].dtype.newbyteorder("="))
                for n in h.columns.names
            }
        ).rename(columns={"gaia_dr3_id": "id"})

    with fits.open(C / "sdss.fits") as h:
        s = t(h[1])
        z = t(h[2])
    cross = pd.read_parquet(old / "cross.parquet")
    meta = pd.read_parquet(old / "meta.parquet").merge(
        cross[["sdss_id", "source_id"]].drop_duplicates(),
        left_on="SDSS_ID",
        right_on="sdss_id",
    )
    meta["id"] = meta.source_id.astype("int64")
    return a, j, x, y, s, z, meta


def roster():
    a, j, x, y, s, z, meta = data()
    b = j["2"].merge(x[["WDJname", "id"]], validate="1:1")
    assert len(b) == 33
    ids = sorted(set(a) | set(b.id))
    cat = []
    for i in ids:
        ss = s[s.id == i]
        p = b[b.id == i]
        xx = x[x.id == i]
        dd = y[y.id == i]
        name = a.get(i) or p.iloc[0].WDJname[2:7] + p.iloc[0].WDJname[12:17]
        if len(p):
            ra, dec = p.iloc[0][["RAJ2000", "DEJ2000"]]
        else:
            ra, dec = ss.iloc[0][["RA", "Dec"]]
        cat.append(
            dict(
                id=i,
                name=name,
                jiang=bool(len(p)),
                adamane=i in a,
                ra=ra,
                dec=dec,
                sloan19=len(z[z.id == i]),
                sloan20=len(meta[meta.id == i]),
                desi=len(dd),
                wd=xx.WDJname.iloc[0] if len(xx) else "",
                type=xx.specType.iloc[0] if len(xx) else "",
            )
        )
    t = pd.DataFrame(cat)
    t.to_csv(C / "targets.csv", index=False)
    y[y.id.isin(ids)].to_csv(C / "desi.csv", index=False)
    z[z.id.isin(ids)].to_csv(C / "sloan.csv", index=False)
    meta[meta.id.isin(ids)].drop_duplicates(["FILE", "id"]).to_csv(
        C / "visits.csv", index=False
    )
    return t


def fetch():
    import requests, sys

    C.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT / "investigations/wd-velocity"))
    import metadata

    if not (old / "meta.parquet").exists():
        _, b, _ = metadata.inputs()
        b.to_parquet(old / "meta.parquet", index=False)
    files = {
        C / "2509.02906.pdf": "https://arxiv.org/pdf/2509.02906v1",
        C
        / "jiang.tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/699/A212&-out.all&-out.max=50000",
        C
        / "sdss.fits": "https://data.sdss.org/sas/dr20/vac/mwm/white-dwarf/da_white_dwarf_binaries/1.0.1/DA_DWD_DR19-1.0.1.fits",
    }
    for label in ["catalogue", "exposures", "RVs"]:
        p = (
            old / "checks" if label == "catalogue" else spectra
        ) / f"DESI_DR1_{label}_1.0.csv.gz"
        files[p] = "https://zenodo.org/records/23453342/files/" + p.name + "?download=1"
    for p, url in files.items():
        p.parent.mkdir(parents=True, exist_ok=True)
        if not p.exists():
            r = requests.get(url, timeout=240)
            r.raise_for_status()
            p.write_bytes(r.content)


if __name__ == "__main__":
    fetch()
    print(roster().shape)
