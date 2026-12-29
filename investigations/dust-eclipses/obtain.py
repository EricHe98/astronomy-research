"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/dust")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
BENCH = {
    "VW Cep": "2278045985170934016",
    "VW B": "2278045985169623936",
    "V505 A": "6878492245987853568",
    "V505 B": "6878492245988253056",
    "V1031 Ori": "3011007889677269888",
    "V471 Tau": "43789772861265792",
}


def download(p, url, params, token, timeout=420):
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
    from hashlib import sha256

    code = kind + "_" + sha256(",".join(ids).encode()).hexdigest()[:20]
    p = download(
        C / (code + ".bin"),
        ESA + "data-server/data",
        dict(
            RETRIEVAL_TYPE=kind,
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        ),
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


AW = "174489098011145216"


def controls():
    def select(k, n):
        f = pd.read_csv(C.parent / "sizing46" / (k + ".csv"), dtype={"source_id": str})
        assert len(f) == 120
        return f.iloc[np.linspace(0, len(f) - 1, n, dtype=int)].source_id.to_list()

    return select("lpv", 24) + select("cep", 12)


def roster():
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    folder = C.parent / "sizing46"
    rows = [
        s.split("\t")
        for s in (folder / "rcb.tsv").read_text(encoding="utf8").splitlines()
        if s.strip() and not s.startswith("#")
    ][3:]
    stars = pd.read_csv(folder / "allstars.csv", dtype={"source_id": str})
    flags = pd.read_csv(folder / "flags.csv", dtype={"source_id": str})
    p = SkyCoord(stars.ra, stars.dec, unit=u.deg)
    out = []
    for name, cl, r, d in rows:
        co = SkyCoord(r, d, unit=(u.hourangle, u.deg))
        dist = co.separation(p).arcsec
        j = np.argmin(dist)
        s = stars.iloc[j].source_id
        assert (
            dist[j] < 1.0
            and s
            in flags.loc[
                flags.has_epoch_astrometry & flags.has_epoch_photometry, "source_id"
            ].to_list()
        )
        out.append([name.strip(), cl.strip(), s, round(dist[j], 3), sum(dist < 2.52)])
    base = pd.DataFrame(out, columns=["name", "type", "source_id", "distance_arcsec", "nearby"])
    assert len(base) == 51 and base.source_id.is_unique
    return base


def metadata():
    """Rebuild the frozen catalogue cuts, including multiple possible counterparts."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    folder = C.parent / "sizing46"
    folder.mkdir(parents=True, exist_ok=True)
    gcvs = download(
        folder / "rcb.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {
            "-source": "B/gcvs/gcvs_cat",
            "-out": "GCVS,VarType,RAJ2000,DEJ2000",
            "VarType": "RCB*",
            "-out.max": 400,
        },
        b"RAJ2000",
    )
    rows = [
        s.split("\t")
        for s in gcvs.read_text(encoding="utf8").splitlines()
        if s.strip() and not s.startswith("#")
    ][3:]
    coords = [SkyCoord(a, b, unit=(u.hourangle, u.deg)) for n, cl, a, b in rows]
    crit = " or ".join(
        f"1=contains(point('ICRS',ra,dec),circle('ICRS',{c.ra.deg:.7f},{c.dec.deg:.7f},0.0007))"
        for c in coords
    )
    stars = query_file(
        folder, "allstars", f"select source_id,ra,dec from gaiadr4.gaia_source where {crit}"
    )
    ids = ",".join(stars.source_id)
    query_file(
        folder,
        "flags",
        f"select source_id,has_epoch_astrometry,has_epoch_photometry from gaiadr4.all_source_flags where source_id in ({ids})",
    )
    query_file(
        folder,
        "counterparts",
        f"select source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,ruwe,ipd_frac_multi_peak from gaiadr4.gaia_source where source_id in ({ids})",
    )
    queries = {
        "lpv": "select top 120 v.source_id,s.mean_mag_g_fov,s.trimmed_range_mag_g_fov from gaiadr4.vari_long_period_variable v join gaiadr4.vari_summary s on v.source_id=s.source_id where s.mean_mag_g_fov between 8 and 14 and s.trimmed_range_mag_g_fov between 3.0 and 9.0 order by v.source_id",
        "cep": "select top 120 source_id,int_average_g,peak_to_peak_g from gaiadr4.vari_cepheid where int_average_g between 7 and 13 and peak_to_peak_g>0.85 order by source_id",
    }
    for k, sql in queries.items():
        query_file(folder, k, sql)


def query_file(folder, name, sql):
    path = folder / (name + ".csv")
    query = path.with_suffix(".adql")
    if query.exists() and query.read_text(encoding="utf8") != sql:
        raise ValueError(f"SQL changed for {name}. Use a fresh cache.")
    if not path.exists():
        r = requests.post(
            ESA + "tap-server/tap/async",
            data=dict(REQUEST="doQuery", LANG="ADQL", QUERY=sql, FORMAT="csv", PHASE="RUN"),
            timeout=60,
            allow_redirects=False,
        )
        r.raise_for_status()
        job = r.headers["Location"]
        for j in range(60):
            time.sleep(3 + j // 6)
            phase = requests.get(job + "/phase", timeout=48)
            phase.raise_for_status()
            if phase.text.strip() == "COMPLETED":
                f = requests.get(job + "/results/result", timeout=80)
                f.raise_for_status()
                if b"source_id" not in f.content[:250]:
                    raise ValueError(str(f.content[:130]))
                path.write_bytes(f.content)
                break
            if phase.text.strip() in ["ERROR", "ABORTED"]:
                raise RuntimeError(job + "/error")
        else:
            raise TimeoutError(job)
    query.write_text(sql, encoding="utf8")
    return pd.read_csv(path, dtype={"source_id": str})


def source_values(folder, target):
    s = pd.read_csv(folder / "counterparts.csv", dtype={"source_id": str}).set_index("source_id")
    return s.loc[target, ["parallax", "parallax_error", "ruwe"]].to_numpy(float)


def field_astrometry(ids):
    """A compact control plate for the two equal-brightness R CrB visits."""
    from crossings import combine, reduce, system

    rows = []
    for start in range(0, len(ids), 8):
        batch = ids[start : start + 8]
        ast = data(batch)
        phot = data(batch, "EPOCH_PHOTOMETRY")
        for k, sid in enumerate(batch, start):
            c = combine(reduce(ast[ast.source_id == sid], phot), floor=0.5)
            assert len(c) > 5
            corrected = system(c, acc=False)[2]
            rows.append(np.c_[np.full(len(c), k), c[:, :5], corrected, c[:, 16:18]])
    return np.round(np.vstack(rows), 8)


def rebuild(destination):
    """Export time-matched summaries, retaining rejected visits and flags."""
    import json

    from crossings import reduce

    metadata()
    groups = roster().to_dict("records")
    cs = controls()
    for i, s in enumerate(cs):
        label = "LPV" if i < 24 else "CEP"
        groups.append(dict(name=f"{label}-{i:02}", type=label, source_id=s))
    for n, s in {**BENCH, "AW Per": AW}.items():
        groups.append(dict(name=n, type="benchmark", source_id=s))
    n = len(groups)
    store = {}
    assert n == 94 and len({r["source_id"] for r in groups}) == n
    for start, stop, size in [(0, 51, 8), (51, 87, 9), (87, n, 1)]:
        for i in range(start, stop, size):
            group = groups[i : min(i + size, stop)]
            ids = [r["source_id"] for r in group]
            p = data(ids, "EPOCH_PHOTOMETRY")
            a = data(ids)
            for r in group:
                sid = r["source_id"]
                ast = a[a.source_id == sid]
                phot = p[p.source_id == sid]
                z = reduce(ast, phot)
                r.update(
                    n_ast=len(ast),
                    n_phot=len(phot),
                    n_common=int(ast.transit_id.isin(phot.transit_id).sum()),
                )
                store[sid] = z
    from alternatives import control_data, tiles
    from hubble import observations, passbands
    from profiles import shape_data, sky_mapper

    target = groups[14]["source_id"]
    assert target == "1224565824009709312"
    ast = data([g["source_id"] for g in groups[8:16]])
    a = ast[ast.source_id == target]
    folder = C.parent / "sizing46"
    store.update(
        source=source_values(folder, target),
        sm=sky_mapper(a, store[target]),
        hst=observations(folder),
        band=passbands(folder),
        **shape_data(target, a, store[target], folder),
    )
    store["ref_ast"] = field_astrometry(store["ref_ids"])
    store.update(control_data(), pc_pixels=tiles(folder))
    np.savez_compressed(destination, index=json.dumps(groups, allow_nan=False), **store)
