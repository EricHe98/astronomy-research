"""Fetch public comparison records. Data access adapted from the HD 206893 and R CrB studies."""

from pathlib import Path
import requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/dimming-disks"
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
    assert isinstance(ids, list) and all(x.isdigit() and len(x) > 15 for x in ids)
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
    p.write_bytes(d.content)
    return pd.read_csv(p, dtype={"source_id": str})


TARGET = ["5199981334076455680", "5996151172781298304"]
BENCH = ["151179966897747840", "174489098011145216"]
CENTERS = [(179.30526, -79.35880), (239.86828, -40.36424)]


def pool(field):
    a, b = CENTERS[field]
    radius = 2.5 if field == 0 else 0.65
    q = f"""select top 500 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.ruwe,g.ipd_frac_multi_peak,distance(point('ICRS',g.ra,g.dec),point('ICRS',{a},{b})) as radius
    from gaiadr4.gaia_source as g join gaiadr4.all_source_flags as h on g.source_id=h.source_id
    where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{a},{b},{radius}))
    and g.phot_g_mean_mag between 10 and 14.5 and g.bp_rp between 1 and 3 and g.ruwe<1.3 and g.ipd_frac_multi_peak=0
    and h.has_epoch_astrometry='true' and h.has_epoch_photometry='true' order by radius"""
    return tap(q, cache("pool", q, ".csv"))


def fetch(ids):
    return [
        data(ids, k) for k in ["EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY", "EPOCH_IMAGE"]
    ]


def controls(field):
    d = pool(field)
    # Spread the references over brightness and keep the reddest in each stratum.
    ids = []
    for a, b in [(10, 11), (11, 12), (12, 13), (13, 14.5)]:
        h = d[(d.phot_g_mean_mag >= a) & (d.phot_g_mean_mag < b)]
        ids.extend(h.nlargest(4, "bp_rp").source_id.tolist())
        ids.extend(h[~h.source_id.isin(ids)].nsmallest(4, "radius").source_id.tolist())
    assert len(set(ids)) >= 20
    return ids


def near(f):
    a, b = CENTERS[f]
    q = f"select source_id,ra,dec,parallax,phot_g_mean_mag,bp_rp,pmra,pmdec,ruwe,ipd_frac_multi_peak from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a},{b},0.005))"
    return tap(q, cache("near", q, ".csv"))
