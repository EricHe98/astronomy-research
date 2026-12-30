"""Fetch public Gaia records. DR4 reader adapted from the TU UMa study."""

from pathlib import Path
import requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/eclipse-drift"
ESA = "https://gea.esac.esa.int/"


def cache(tag, content, suffix):
    C.mkdir(exist_ok=True, parents=True)
    return C / (tag + "-" + sha256(content.encode()).hexdigest()[:20] + suffix)


def download(p, url, params, token, timeout=420):
    C.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        for i in range(8):
            try:
                r = requests.get(url, params=params, timeout=(24, timeout))
                r.raise_for_status()
                b = r.content
                if (
                    not b.startswith(b"PK")
                    and not b.startswith(b"\x1f\x8b")
                    and token not in b[:6000]
                ):
                    raise ValueError(repr(b[:250]))
                p.write_bytes(b)
                break
            except Exception as e:
                print(p.name, i, type(e).__name__, flush=True)
                if i == 7:
                    raise
                time.sleep(7)
    return p


def data(ids, kind="EPOCH_ASTROMETRY"):
    code = kind + "_" + sha256(",".join(ids).encode()).hexdigest()[:20]
    p = download(
        C / (code + ".bin"),
        ESA + "data-server/data",
        {
            "RETRIEVAL_TYPE": kind,
            "ID": ",".join(ids),
            "RELEASE": "Gaia DR4",
            "FORMAT": "csv",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "VALID_DATA": "false",
        },
        b"source_id",
    )
    b = p.read_bytes()
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            parts = [z.read(k) for k in z.namelist() if k.endswith((".csv", ".csv.gz"))]
    else:
        parts = [b]
    d = pd.concat(
        [
            pd.read_csv(
                io.BytesIO(gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x),
                dtype={"source_id": str, "transit_id": str},
            )
            for x in parts
        ],
        ignore_index=True,
    )
    assert set(d.source_id) == set(ids)
    return d


def vector(x):
    return np.asarray(str(x).strip("()").split(","), float)


def tap(q, p):
    if p.exists():
        return pd.read_csv(p, dtype={"source_id": str})
    base = "https://gea.esac.esa.int/tap-server/tap/"
    r = requests.post(
        base + "async",
        data={
            "REQUEST": "doQuery",
            "QUERY": q,
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
        },
        allow_redirects=False,
        timeout=60,
    )
    r.raise_for_status()
    url = r.headers["Location"]
    for _ in range(100):
        phase = requests.get(url + "/phase", timeout=30)
        phase.raise_for_status()
        if phase.text.strip() == "COMPLETED":
            break
        if phase.text.strip() in ("ERROR", "ABORTED"):
            raise ValueError(requests.get(url + "/error").text[:1800])
        time.sleep(2)
    else:
        raise TimeoutError()
    d = requests.get(url + "/results/result", timeout=120)
    d.raise_for_status()
    if b"source_id" not in d.content[:500]:
        raise ValueError(d.text[:500])
    p.write_bytes(d.content)
    return pd.read_csv(p, dtype={"source_id": str})


def compress(d):
    rows = []
    for r in d.itertuples():

        def v(x):
            a = vector(x)
            return a if a.size == 10 else np.full(10, np.nan)

        tcb = v(r.obs_time_tcb) / 86400e9 + 55197.0
        angle = v(r.scan_pos_angle)
        y = v(r.centroid_pos_al)
        err = v(r.centroid_pos_error_al)
        f = v(r.ccd_proc_flags)
        col = v(r.colour_factor_al)
        valid = np.isfinite(
            y + err + angle + tcb + r.parallax_factor_al + r.obs_time_bary_corr
        ) & (err > 0)
        valid[0] = False
        # Explicit sensitivity to retaining AF measurements with processing flags.
        mask = valid & (np.mod(f, 16) == 0)
        agis = np.array(
            [
                z.strip().lower() == "true"
                for z in str(r.used_by_agis_al).strip("()").split(",")
            ]
        )
        j = valid & agis if agis.size == 10 else np.zeros(10, bool)
        row = dict(
            source_id=r.source_id,
            transit_id=r.transit_id,
            n=int(mask.sum()),
            finite=int(valid.sum()),
            agis=int(j.sum()),
            blend=int(r.multipeak or r.blended),
            g=r.g_mag,
        )
        if valid.sum() >= 3:
            use = mask if mask.sum() >= 3 else valid

            def med(a):
                return np.median(a[use])

            t = med(tcb) + r.obs_time_bary_corr / 86400e9
            mjd = (
                t - 1.550519768e-8 * (t + 2400000.5 - 2443144.5003725) - 6.55e-5 / 86400
            )
            row.update(
                mjd=mjd,
                angle=med(angle),
                par=r.parallax_factor_al,
                color=med(col),
                gate=med(v(r.gates)),
                al=med(y),
                all_al=np.median(y[valid]),
                agis_al=np.median(y[j]) if j.sum() >= 3 else np.nan,
                err=1.253314
                * max(med(err), 1.4826 * med(abs(y - med(y))))
                / np.sqrt(use.sum()),
            )
        rows.append(row)
    a = (
        pd.DataFrame(rows)
        .sort_values(["source_id", "mjd", "transit_id"], na_position="last")
        .reset_index(drop=True)
    )
    assert not a.duplicated(["source_id", "transit_id"]).any()
    return a


def write(df, name):
    df.to_csv(
        ROOT / (str(name) + ".csv.gz"),
        index=False,
        float_format="%.16g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )


def group(name, sids):
    chunks = [sids[i : i + 8] for i in range(0, len(sids), 8)]
    with ThreadPoolExecutor(3) as ex:
        groups = list(ex.map(data, chunks))
    a = pd.concat(groups, ignore_index=True)
    x = compress(a)
    meta = a.groupby("source_id")[["ra0", "dec0"]].first()
    assert not x.duplicated(["source_id", "transit_id"]).any()
    d = x.merge(meta, on="source_id", validate="m:1")
    write(d, name)
    print(name, len(d), len(d[d.n >= 3]), len(d.source_id.unique()), flush=True)
    return d


IDS = {
    "DE": "1550299304833675392",
    "RR": "4788741548375134336",
    "HD": "3238810137558836352",
}


def sample():
    q = (
        "select source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,ruwe from gaiadr4.gaia_source where source_id in ("
        + ",".join(IDS.values())
        + ")"
    )
    meta = tap(q, cache("positions", q, ".csv")).set_index("source_id")
    print(meta.to_string())
    fields = {}
    for star in ["DE", "RR"]:
        a = meta.loc[IDS[star]]
        q = f"select source_id,ra,dec,phot_g_mean_mag,bp_rp, distance(POINT('ICRS',ra,dec),POINT('ICRS',{a.ra},{a.dec})) as sep from gaiadr4.gaia_source where 1=contains(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a.ra},{a.dec},1.5)) and phot_g_mean_mag between {a.phot_g_mean_mag-.3} and {a.phot_g_mean_mag+.3}"
        d = tap(q, cache("field", q, ".csv")).sort_values(["sep", "source_id"])
        fields[star] = d.loc[d.sep > 0.01].iloc[:20].source_id.to_list()
        assert len(fields[star]) == 20
    return fields


if __name__ == "__main__":
    group("benchmark", [IDS["HD"]])
    from sky import scan, read

    x = scan(read("benchmark"))[0]
    print("period", x)
    assert abs(x[1] / 2117.3 - 1) < 0.1
    fields = sample()
    for k, ids in fields.items():
        group(k, [IDS[k]] + ids)
