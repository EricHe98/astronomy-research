"""Build the 69-star parent sample from authors' TeX. No outcome fields."""

import tarfile
import time
from pathlib import Path
from urllib.parse import urljoin

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/agb")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"


def tap(q, path, base=ESA + "tap-server/tap/sync"):
    if not path.exists():
        if base.startswith(ESA):
            data = dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY=q,
                PHASE="RUN",
                MAXREC=100000,
            )
            r = requests.post(
                ESA + "tap-server/tap/async",
                data=data,
                allow_redirects=False,
                timeout=60,
            )
            r.raise_for_status()
            job = urljoin(ESA, r.headers["Location"])
            for _ in range(150):
                time.sleep(3)
                phase = requests.get(job + "/phase", timeout=60).text.strip()
                if phase == "COMPLETED":
                    break
                if phase == "PENDING":
                    requests.post(
                        job + "/phase", data={"PHASE": "RUN"}, timeout=40
                    ).raise_for_status()
                if phase in ("ERROR", "ABORTED"):
                    raise ValueError(
                        requests.get(job + "/error", timeout=50).text[-900:]
                    )
            else:
                raise TimeoutError(job)
            r = requests.get(job + "/results/result", timeout=150)
        else:
            r = requests.post(
                base,
                data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
                timeout=110,
            )
        if not r.ok or r.content.lstrip().startswith(b"<"):
            raise ValueError(str(r.status_code) + " " + r.text[380:1250])
        path.write_bytes(r.content)
    return pd.read_csv(path, dtype={"source_id": str, "dr3_source_id": str, "dr3": str})


def roster():
    path = C / "papers/2406.07196.src"
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        r = requests.get("https://arxiv.org/src/2406.07196", timeout=90)
        r.raise_for_status()
        path.write_bytes(r.content)
    with tarfile.open(path) as tf:
        text = (
            tf.extractfile(next(t for t in tf if t.name.endswith("46330corr.tex")))
            .read()
            .decode()
        )

    def table(label, n):
        result = {}
        for line in (
            text.split(r"\label{table:" + label + "}")[1]
            .split(r"\end{" + ("longtable" if n == 10 else "tabular") + "}")[0]
            .splitlines()
        ):
            fields = [" ".join(z.split()) for z in line.split(r"\\")[0].split("&")]
            if fields[0].isdigit() and len(fields) == n:
                result[int(fields[0])] = fields
        return result

    ids = table("candidates", 10)
    rows = []
    for i, r in table("postAGB", 14).items():
        a = ids[i]
        rows.append([i, a[1], a[2], *a[3:6], a[9], *r[1:6], *r[7:10], r[12]])
    df = pd.DataFrame(
        rows,
        columns="num name published_id ra dec G flags pc pc_lo pc_hi AV Teff logL logL_lo logL_hi sed".split(),
    )
    assert df.sed.value_counts().to_dict() == dict(disc=18, shell=29, stellar=22)
    df["AV_upper"] = df.AV.str.contains("<")
    df["AV"] = df.AV.str.strip("$<")
    for col in "ra dec G pc pc_lo pc_hi AV Teff logL logL_lo logL_hi".split():
        df[col] = pd.to_numeric(df[col])
    return df


def cones(d, r):
    return " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{z.ra},{z.dec},{r / 3600:.9f}))"
        for z in d.itertuples()
    )


def sky(d):
    cat = tap(
        "SELECT source_id,ra,dec,phot_g_mean_mag,pmra,pmdec FROM gaiadr3.gaia_source WHERE "
        + cones(d, 6),
        C / "dr3.csv",
    )
    return cat


def nearest(row, cat):
    sep = (
        np.hypot((cat.ra - row.ra) * np.cos(np.radians(row.dec)), cat.dec - row.dec)
        * 3600
    )
    j = sep.idxmin()
    return float(sep.loc[j]), cat.loc[j]


def identities():
    d = roster()
    g = sky(d)
    dr3 = []
    for r in d.itertuples():
        sep, a = nearest(r, g)
        assert (
            sep < 2
            and abs(a.phot_g_mean_mag - r.G) < 0.25
            and r.published_id == a.source_id
        )
        dr3.append(a.source_id)
    d["dr3"] = dr3
    ids = ",".join(dr3)
    ng = tap(
        f"SELECT dr3_source_id,source_id,angular_distance,probable_match FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})",
        C / "map.csv",
    )
    match = tap(
        "select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,ref_epoch from gaiadr4.gaia_source where "
        + cones(d, 6),
        C / "gaia4_id.csv",
    ).set_index("source_id")
    result = []
    for r in d.itertuples():
        q = ng[ng.dr3_source_id == r.dr3].sort_values("angular_distance")
        assert q.probable_match.sum() == 1 or r.num == 117
        ident = q.iloc[0].source_id
        a = match.loc[ident]
        assert ident == r.dr3 and abs(a.phot_g_mean_mag - r.G) < 0.5
        sep = 3600 * np.hypot((a.ra - r.ra) * np.cos(np.radians(a.dec)), a.dec - r.dec)
        assert sep < 1.5
        result.append([ident, q.iloc[0].probable_match, a.ra, a.dec, a.phot_g_mean_mag])
    d[["dr4", "probable", "ra4", "dec4", "G4"]] = pd.DataFrame(result)
    return d


def wise(r):
    q = (
        "SELECT ra,dec,designation,w1mpro,w1sigmpro,w2mpro,w1sat,w2sat FROM allwise_p3as_psd WHERE "
        + cones(pd.DataFrame([r._asdict()]), 8)
    )
    p = C / f"w{r.num}.csv"
    if not p.exists():
        a = requests.get(
            "https://irsa.ipac.caltech.edu/TAP/sync",
            params=dict(REQUEST="doQuery", QUERY=q, LANG="ADQL", FORMAT="csv"),
            timeout=80,
        )
        a.raise_for_status()
        if b"ra,dec," not in a.content[:150]:
            raise ValueError(a.text[360:750])
        p.write_bytes(a.content)
    f = pd.read_csv(p)
    if len(f):
        return nearest(r, f)


# Literature labels are never passed to the orbit finder.
# Source numbers as printed in Tables A.1/A.2. Orders follow the cited orbit tables.
OOMEN = {
    2: 289.1,
    27: 1394,
    45: 906.3,
    132: 1818,
    135: 1288.6,
    141: 649.8,
    144: 363.3,
    148: 115.951,
    153: 1989,
}
K = {
    2: "17534+2603",
    27: "17038-4815",
    41: "10456-5712",
    42: "11385-5517",
    45: "12222-4652",
    98: "18158-3445",
    127: "18564-0814",
    128: "20160+2734",
    129: "09060-2807",
    132: "19199+3950",
    135: "07008+1050",
    141: "16230-3410",
    143: "18123+0511",
    144: "17279-1119",
    148: "07140-2321",
    153: "11000-6153",
    156: "13110-5425",
}


def sample():
    from concurrent.futures import ThreadPoolExecutor

    d = identities()
    d["IRAS_K22"] = d.num.map(K)
    d["benchmark_d"] = d.num.map({**OOMEN, 18: 1105})
    d["other_K22_d"] = d.num.map({41: 572, 129: 372})
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(wise, d.itertuples()))
    d[["sep_wise", "allwise", "W1", "W2", "w1sat", "w2sat"]] = pd.DataFrame(
        [
            [z[0], z[1].designation, z[1].w1mpro, z[1].w2mpro, z[1].w1sat, z[1].w2sat]
            if z
            else [None] * 6
            for z in rows
        ]
    )
    d["pilot"] = False
    for value in [d.W1.min(), 3.0, 7.0, 10.0, d.W1.max()]:
        d.loc[(d.W1 - value).abs().idxmin(), "pilot"] = True
    assert d.pilot.sum() == 5
    d["wd"] = d.num.map(lambda x: f"P{x:03d}")
    d.to_csv("sample.csv", index=False, lineterminator="\n", float_format="%.12g")
    return d


if __name__ == "__main__":
    d = sample()
    print(d[d.pilot][["num", "name", "W1", "W2", "w1sat", "w2sat"]])
