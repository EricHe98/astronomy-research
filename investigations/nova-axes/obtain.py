"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/axes")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
IDS = {
    "BH1": "4373465352415301632",
    "BH3": "4318465066420528000",
    "T": "1220110705972528512",
    "RS": "4174878674679897344",
    "V": "4077352126434336640",
}
ORBS = [IDS[k] for k in ("T", "RS", "V")]


def download(p, url, params, token, timeout=230):
    if not p.exists():
        for i in range(4):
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
                if i == 3:
                    raise
                time.sleep(7)
    return p


def tap(name, sql):
    p = download(
        C / (name + ".csv"),
        ESA + "tap-server/tap/sync",
        dict(REQUEST="doQuery", LANG="ADQL", QUERY=sql, FORMAT="csv"),
        b"source_id",
    )
    return pd.read_csv(p, dtype={"source_id": str})


def meta(name):
    ra, de, R, g1, g2 = (267.55484, -6.70794, 3.0, 9.7, 11.0)
    sql = f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry,f.has_epoch_photometry
 FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id
 WHERE g.phot_g_mean_mag BETWEEN {g1} AND {g2} AND
 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{ra},{de},{R}))"""
    d = tap(name + "pool", sql)
    t = d[d.source_id == IDS[name]].iloc[0]
    a = d[(d.source_id != IDS[name]) & d.has_epoch_astrometry].dropna().copy()
    a["metric"] = ((a.phot_g_mean_mag - t.phot_g_mean_mag) / 0.35) ** 2 + (
        (a.bp_rp - t.bp_rp) / 0.5
    ) ** 2
    a = a.sort_values(["metric", "source_id"]).head(24)
    assert len(a) >= 16
    return a


def data(ids, kind="EPOCH_ASTROMETRY"):
    code = kind + "_" + ids[0] + "_" + str(len(ids))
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


def vector(x):
    return np.asarray(str(x).strip("()").split(","), float)


def reduce_scan(g, photo=None):
    assert g.transit_id.is_unique and g.source_id.nunique() == 1
    if photo is not None:
        photo = photo[photo.source_id == g.source_id.iloc[0]].set_index("transit_id")
        assert photo.index.is_unique
    a = []
    for r in g.itertuples():
        accepted = np.array([i.strip() == "true" for i in r.used_by_agis_al.strip("()").split(",")])
        t = (vector(r.obs_time_tcb) + r.obs_time_bary_corr) / 86400.0e9 + 55197.5
        pa = vector(r.scan_pos_angle)
        w = vector(r.centroid_pos_al)
        e = vector(r.centroid_pos_error_al)
        ok = np.isfinite(w + e + pa + t + r.parallax_factor_al) & (e > 0)
        ok[0] = False
        if sum(ok) < 3:
            continue
        good = ok & accepted
        keep = good if sum(good) >= 3 else ok

        def stats(m):
            y = np.median(w[m])
            err = max(np.median(e[m]), 1.4826 * np.median(abs(w[m] - y)))
            return [y, 1.2533 * err / np.sqrt(sum(m))]

        flux = col = rp = 0.0
        if photo is not None and r.transit_id in photo.index:
            f = photo.loc[r.transit_id]
            if np.isfinite(f.g_flux) and f.g_flux > 0:
                flux = f.g_flux
            if np.isfinite(f.rp_flux):
                rp = f.rp_flux
            if np.isfinite(f.bp_mag + f.rp_mag):
                col = f.bp_mag - f.rp_mag
        gate = np.median(vector(r.gates)[keep])
        a.append(
            [
                np.median(t[keep]),
                np.median(pa[keep]),
                r.parallax_factor_al,
                *stats(keep),
                sum(good),
                *stats(ok),
                sum(ok),
                int(r.blended or r.multipeak),
                flux,
                col,
                gate,
                ((int(r.transit_id) >> 15) & 3),
                np.median(vector(r.colour_factor_al)[keep]),
                rp,
            ]
        )
    return np.round(sorted(a), 8)


def packets(ids, photo=None):
    d = data(ids)
    return {sid: reduce_scan(b, photo) for sid, b in d.groupby("source_id")}


HST = ["j9sga2030", "j9sga2040", "j9sga2050", "j9sga2060", "j9sg02020", "j9sg02010"]
CHANDRA = [7457, 9952, 12403, 12404]


def image_path(k):
    if k in CHANDRA:
        f = f"acisf{k:05d}N003_evt2.fits.gz"
        return download(
            C / f,
            f"https://heasarc.gsfc.nasa.gov/FTP/chandra/data/byobsid/{k % 10}/{k}/primary/{f}",
            {},
            b"SIMPLE",
        )
    f = k + "_drz.fits"
    return download(
        C / f,
        "https://mast.stsci.edu/api/v0.1/Download/file",
        dict(uri="mast:HST/product/" + f),
        b"SIMPLE",
        135,
    )


def rvinput(k):
    r = data(ORBS[:2] if k != "V" else [IDS["V"]], "EPOCH_SPECTRUM_RVS")
    u = data(ORBS, "EPOCH_PARAMETERS_RVS_SINGLE")
    r = r[(r.source_id == IDS[k]) & ~r.is_contaminated].sort_values("obs_time_rv")
    b = u[u.source_id == IDS[k]].set_index("transit_id").reindex(r.transit_id)
    rv = np.where(b.rv_validity_flag == True, b.radial_velocity, np.nan)
    return (
        r.obs_time_rv.to_numpy() + 55197.5,
        np.vstack([vector(v) for v in r.flux]),
        np.vstack([vector(v) for v in r.flux_error]),
        rv,
    )


def uves():
    sql = "SELECT TOP 1000 * FROM ivoa.ObsCore WHERE s_ra between 267.550 and 267.560 and s_dec between -6.713 and -6.703 and instrument_name = 'UVES'"
    u = pd.read_csv(
        download(
            C / "uv0.csv",
            "https://archive.eso.org/tap_obs/sync",
            dict(REQUEST="doQuery", LANG="ADQL", QUERY=sql, FORMAT="csv"),
            b"dp_id",
        )
    )
    d = u[u.t_min.between(54000, 59000) & (u.em_max > 5.5e-7)].sort_values("t_min")
    assert len(u) < 1000 and d.target_name.eq("RS Oph").all() and len(d) == 73 and d.dp_id.is_unique
    return d


def eso(key):
    return download(
        C / (key.replace(":", "_") + ".fits"),
        "https://dataportal.eso.org/dataPortal/file/" + key,
        {},
        b"SIMPLE",
    )


def oldtable():
    """Night medians of published velocities. Five CASLEO rows have only the wings."""
    import re
    from collections import defaultdict

    from obtain import C, download
    from pypdf import PdfReader

    p = download(C / "0902.2177.pdf", "https://arxiv.org/pdf/0902.2177", {}, b"%PDF")
    rows = defaultdict(list)
    for page in PdfReader(p).pages:
        for l in page.extract_text().splitlines():
            if not re.match(r"^\d{5}\.\d+ ", l):
                continue
            tok = l.split()
            t = float(tok[0])
            k = tok[-1]
            assert k in ["CASLEO", "DK94", "FJHS00"]
            if k != "CASLEO" or "±" in tok[3]:
                rows[k].append([t, float(tok[2])])
            if k == "CASLEO":
                if "±" not in tok[3]:
                    rows["wings"].append([t, float(tok[2])])
                elif len(tok) >= 9 and "±" not in tok[7]:
                    rows["wings"].append([t, float(tok[6])])
    out = {}
    for k, x in rows.items():
        a = np.array(x)
        night = np.floor(a[:, 0])
        out[k] = np.array([np.median(a[night == j], axis=0) for j in np.unique(night)])
        print(k, len(x), len(out[k]))
    return out


def build():
    """Rebuild the reduced measurements. No stored pickles or raw archives."""
    import json
    from hashlib import sha256

    import aras
    import images
    import lines
    import tracers
    import uves

    a = {}
    manifest = {}
    ledger, u, shapes, counts = uves.products()
    a.update(
        uv=u,
        peaks=shapes,
        nlines=counts,
        alpha=uves.profiles(ledger),
        legacy=uves.older_band(ledger),
        bands=tracers.test_bands(ledger),
        cores=tracers.cores(ledger),
    )
    a["mag"] = tracers.mag(ledger)
    manifest["uv"] = ledger
    print("VLT complete", flush=True)
    log, records, air = aras.reduce_amas(ledger)
    manifest["aras"] = log
    a["air"] = air
    subset = [[None, None, r[2], "VLT"] for r in ledger if not r[4]]
    for key, corr in [
        ("ARAS", air[:, 0] - air[:, 1]),
        ("header", air[:, 0] - np.array([float(r[6]) for r in log])),
    ]:
        v, h = aras.velocity(records, corr)
        a[key] = aras.summarize(log, v, h)[2]
        if key == "ARAS":
            a["individual"] = v
            a["local"] = aras.local(records, corr)
    for j, (v, h) in enumerate(aras.resolution(ledger, records, log)):
        # Use the OTHER template only when injecting an ordinary giant.
        if j:
            v = v[:, (np.arange(v.shape[1]) // 2) % 2 != (j - 1)]
        a[["blur", "injectA", "injectB"][j]] = aras.summarize(subset if j == 0 else log, v, h)[2]
    print("ARAS complete", flush=True)
    stamps, plates, maps, manifest["images"] = images.cutouts()
    a.update(stamps=stamps, cd=plates, xray=maps)
    a.update(oldtable())
    photo = data(ORBS, "EPOCH_PHOTOMETRY")
    main = packets(list(IDS.values()), photo)
    ids = meta("RS").source_id.to_list()
    background = packets(ids)
    manifest["ids"] = IDS
    manifest["controls"] = ids
    for j, s in enumerate(ids):
        a["field" + str(j)] = background[s]
    for k, s in IDS.items():
        a["scan" + k] = main[s]
    a.update(lines.release())
    nss = tap(
        "nss",
        "select * from gaiadr4.nss_two_body_orbit where source_id in (" + ",".join(ORBS) + ")",
    )
    assert nss.source_id.to_list() == [IDS["RS"]]
    a["nss"] = nss[
        [
            "period",
            "period_error",
            "inclination",
            "inclination_error",
            "pos_ascending_node",
            "pos_ascending_node_error",
            "semi_major_axis",
            "semi_major_axis_error",
            "parallax",
            "parallax_error",
        ]
    ].values[0]
    manifest["sha256"] = {
        p.name: sha256(p.read_bytes()).hexdigest()
        for p in [
            *(eso(k) for k in tracers.REFS),
            C / "0902.2177.pdf",
            C / "nss.csv",
            C / "RSpool.csv",
            C / "uv0.csv",
            *(C.glob("EPOCH_*.bin")),
        ]
    }
    a["metadata"] = json.dumps(manifest, allow_nan=False)
    return {k: np.round(x, 7) if np.asarray(x).dtype.kind == "f" else x for k, x in a.items()}


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 2:
        raise SystemExit("Supply an output archive path, e.g. python obtain.py fresh.npz")
    a = build()
    with open(sys.argv[1], "xb") as stream:
        np.savez_compressed(stream, **a)
