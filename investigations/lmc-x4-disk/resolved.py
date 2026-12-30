"""Resolved pre-TESS comparison at ESA. All source IDs are decimal strings."""

from obtain import C, requests, np, io, ZipFile, time, hashlib
import pandas as pd
from clock import ROOT
import gzip

TARGET = "4660300345280168192"
q = """SELECT TOP 100 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.phot_g_n_obs,g.ruwe,g.ipd_frac_multi_peak,h.has_epoch_photometry,distance(point('ICRS',g.ra,g.dec),point('ICRS',83.20637,-66.37033)) as radius
FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS h ON g.source_id=h.source_id WHERE
1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',83.20637,-66.37033,0.1)) AND (g.phot_g_mean_mag BETWEEN 13 AND 15.2 OR distance(point('ICRS',g.ra,g.dec),point('ICRS',83.20637,-66.37033))<0.008) ORDER BY radius"""


def query():
    C.mkdir(parents=True, exist_ok=True)
    p = C / ("pool-" + hashlib.sha256(q.encode()).hexdigest()[:20] + ".csv")
    if not p.exists():
        base = "https://gea.esac.esa.int/tap-server/tap/async"
        r = requests.post(
            base,
            data=dict(
                REQUEST="doQuery", QUERY=q, LANG="ADQL", FORMAT="csv", PHASE="RUN"
            ),
            allow_redirects=False,
            timeout=75,
        )
        r.raise_for_status()
        job = r.headers["Location"]
        for _ in range(150):
            state = requests.get(job + "/phase", timeout=30).text.strip()
            if state == "COMPLETED":
                break
            if state in ["ERROR", "ABORTED"]:
                raise ValueError(state)
            time.sleep(3)
        else:
            raise TimeoutError
        z = requests.get(job + "/results/result", timeout=90)
        z.raise_for_status()
        assert TARGET.encode() in z.content
        p.write_bytes(z.content)
    d = pd.read_csv(p, dtype={"source_id": str})
    return d[
        (d.source_id == TARGET)
        | (
            (d.radius > 0.008)
            & d.has_epoch_photometry
            & d.phot_g_mean_mag.between(13, 15.2)
        )
    ]


def gaia(ids, ccd=False):
    data = ",".join(ids)
    p = C / (
        ("ccd-" if ccd else "valid-")
        + hashlib.sha256(data.encode()).hexdigest()[:20]
        + ".bin"
    )
    if not p.exists():
        url = "https://gea.esac.esa.int/data-server/data"
        r = requests.get(
            url,
            params=dict(
                RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD" if ccd else "EPOCH_PHOTOMETRY",
                ID=data,
                RELEASE="Gaia DR4",
                FORMAT="csv",
                DATA_STRUCTURE="DATAMODEL_GAIA",
                VALID_DATA="true",
            ),
            timeout=(20, 150),
        )
        r.raise_for_status()
        assert (
            r.content.startswith((b"PK", b"\x1f\x8b"))
            or b"source_id" in r.content[:4000]
        )
        p.write_bytes(r.content)
    b = p.read_bytes()
    if b.startswith(b"PK"):
        with ZipFile(io.BytesIO(b)) as z:
            parts = [z.read(k) for k in z.namelist() if k.endswith((".csv", ".csv.gz"))]
    else:
        parts = [b]
    frame = pd.concat(
        [
            pd.read_csv(
                io.BytesIO(gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x),
                dtype={"source_id": str, "transit_id": str},
            )
            for x in parts
        ],
        ignore_index=True,
    )
    assert set(frame.source_id) == set(ids)
    return frame


def reduce(d):
    from astropy.time import Time

    def array(x):
        return np.array(x.strip("()").split(","), float)

    a = np.stack([array(s) for s in d.af_flux])
    b = np.stack([array(s) for s in d.af_obs_time])
    v = np.isfinite(a) & (a > 0) & np.isfinite(b)
    good = np.any(v, axis=1)
    out = (
        d.loc[good, ["source_id", "transit_id"]]
        .rename(columns={"source_id": "id", "transit_id": "visit"})
        .copy()
    )
    out["n"] = v[good].sum(1)
    out["t_g"] = Time(
        55197 + np.nanmedian(np.where(v, b, np.nan)[good], axis=1),
        format="mjd",
        scale="tcb",
    ).tdb.mjd
    out["g"] = np.nanmedian(np.where(v, a, np.nan)[good], axis=1)
    flags = np.stack([array(s) for s in d.phot_ccd_proc_flags])[:, 1:10]
    ok = v & (flags == 0)
    out["n_strict"] = ok[good].sum(1)
    out["strict"] = np.array(
        [
            np.median(row[keep]) if keep.any() else np.nan
            for row, keep in zip(a[good], ok[good])
        ]
    )
    return out


def export():
    from astropy.time import Time

    ids = query().source_id.tolist()
    assert ids[0] == TARGET and len(ids) == 29
    curves = [reduce(gaia([TARGET], True))]
    for i in range(1, len(ids), 4):
        curves.append(reduce(gaia(ids[i : i + 4], True)))
    d = pd.concat(curves, ignore_index=True)
    aux = gaia([TARGET]).copy()
    for b in ["bp", "rp"]:
        keep = aux[b + "_obs_time"].notna()
        aux.loc[keep, "t_" + b] = Time(
            55197 + aux.loc[keep, b + "_obs_time"].values, format="mjd", scale="tcb"
        ).tdb.mjd
        aux[b] = aux[b + "_flux"]
    tmp = aux.rename(
        columns={"source_id": "id", "transit_id": "visit", "g_flux": "avg"}
    )
    data = d.merge(
        tmp[["id", "visit", "avg", "t_bp", "bp", "t_rp", "rp"]],
        on=["id", "visit"],
        how="left",
        validate="one_to_one",
    )
    data.sort_values(["id", "t_g"]).to_csv(
        ROOT / "gaia.csv.gz",
        index=False,
        float_format="%.12g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )
    print(len(data), data.id.nunique(), len(data[data.id == TARGET]))


if __name__ == "__main__":
    export()
