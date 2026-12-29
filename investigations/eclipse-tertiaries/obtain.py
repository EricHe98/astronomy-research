"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/tertiaries")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
IDS = {
    "BH1": "4373465352415301632",
    "BH2": "5870569352746779008",
    "BH3": "4318465066420528000",
    "CY": "101358960442870528",
    "VP": "5517171678276669696",
}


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
    ra, de, R, g1, g2 = {
        "VP": (119.56012, -49.24487, 30, 3.9, 5.05),
        "CY": (36.50580, 22.44582, 1.25, 11.4, 12.2),
    }[name]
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
    a = a.sort_values(["metric", "source_id"]).head(16)
    assert len(a) >= 12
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


BH = [IDS[k] for k in ("BH1", "BH2", "BH3")]
TARGET = [IDS[k] for k in ("CY", "VP")]


def fetch():
    def pool(k):
        a = meta(k)
        print("pool", k, len(a), flush=True)
        g = data(a.source_id.to_list())
        print("done", k, len(g), flush=True)

    def one(args):
        a = data(*args)
        print(args[1], args[0][0], len(a), flush=True)

    with ThreadPoolExecutor(4) as ex:
        jobs = [
            ex.submit(one, (a, kind))
            for a, kind in [
                (BH, "EPOCH_ASTROMETRY"),
                (TARGET, "EPOCH_ASTROMETRY"),
                (TARGET, "EPOCH_PHOTOMETRY"),
            ]
        ]
        jobs += [ex.submit(pool, k) for k in ("CY", "VP")]
        for j in jobs:
            j.result()


def vector(x):
    return np.asarray(str(x).strip("()").split(","), float)


def reduce_scan(g, photo=None, corrected=0):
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
        if corrected:
            # DR4 §11.1.3.1 supplementary AstroFlagFilter. Gate 4, not gate 0.
            flags = vector(r.ccd_proc_flags)
            special = np.where(
                np.arange(len(flags)) == 1, np.isin(flags, [9024, 9040]), flags == 832
            )
            ok &= np.isin(flags, [0, 8192]) | ((vector(r.gates) == 4) & special)
            if r.blended or ok.sum() < corrected:
                continue
        if sum(ok) < 3:
            continue
        good = ok & accepted
        keep = good if sum(good) >= 3 else ok
        if corrected:
            keep = ok.copy()
            if corrected == 5:
                delta = abs(w - np.median(w[keep]))
                keep &= delta <= 3 * 1.4826 * np.median(delta[keep])
                if keep.sum() < 5:
                    continue
            good = keep

        def stats(m):
            y = np.median(w[m])
            err = max(np.median(e[m]), 1.4826 * np.median(abs(w[m] - y)))
            return [y, 1.2533 * err / np.sqrt(sum(m))]

        flux = col = 0.0
        if photo is not None and r.transit_id in photo.index:
            f = photo.loc[r.transit_id]
            if np.isfinite(f.g_flux) and f.g_flux > 0:
                flux = f.g_flux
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
            ]
        )
    return np.round(sorted(a), 8)


def packets(ids, photo=None):
    d = data(ids)
    return {sid: reduce_scan(b, photo) for sid, b in d.groupby("source_id")}


def priors():
    import hashlib

    p = download(
        C / "mini_agatha.zip",
        "https://zenodo.org/records/17986248/files/mini_agatha.zip",
        dict(download=1),
        b"PK",
    )
    assert hashlib.md5(p.read_bytes()).hexdigest() == "8691dcdf6f2fd7a39425148574b7869b"
    with zipfile.ZipFile(p) as z:
        for name, root in [("CY", "CYAri"), ("VP", "HIP38957")]:
            files = [n for n in z.namelist() if root in n and "posterior_006.txt" in n]
            assert len(files) == 1
            d = pd.read_csv(z.open(files[0]), sep=r"\s+")
            df = pd.read_csv(z.open(f"mini_agatha/data/{root}/{root}_hipgaia.hg123"), sep=r"\s+")
            t = pd.read_csv(
                z.open(f"mini_agatha/data/{root}/{root}_eb.tim1"), sep=r"\s+"
            ).to_numpy()
            x = np.c_[
                d.Pd1,
                d.e1,
                d.omega1,
                d.Mo1,
                d.Inc1,
                d.Omega1,
                d.K1 / 1000,
                df.parallax.iloc[-1] - d.dplx,
                d.Mstar,
                d.ti,
                d.gi,
                d.hi,
            ]
            jj = np.random.default_rng(42025).choice(len(x), 1024, replace=False)
            t[:, 0] -= 2400000
            yield name, np.round(x[jj], 9), np.round(t, 9)


SECTORS = (18, 42, 43, 58, 70, 71, 85)


def tess(sec):
    import hashlib

    from astropy.io import fits

    s = f"s{sec:04d}"
    t = f"{247003050:016d}"
    path = "/".join(t[i : i + 4] for i in range(0, 16, 4))
    url = f"https://archive.stsci.edu/hlsps/tess-spoc/{s}/target/{path}/hlsp_tess-spoc_tess_phot_{t}-{s}_tess_v1_lc.fits"
    p = download(C / f"{s}.fits", url, {}, b"SIMPLE")
    with fits.open(p, memmap=False) as h:
        assert int(h[0].header["TICID"]) == int(t) and int(h[0].header["SECTOR"]) == sec
        tab = h[1].data
        t = tab["TIME"].astype(float) + 57000.0
        y = tab["SAP_FLUX"].astype(float)
        z = tab["PDCSAP_FLUX"].astype(float)
        q = tab["QUALITY"].astype(np.int64)
        dt = float(h[1].header["TIMEDEL"])
        assert h[1].header["BJDREFI"] == 2457000 and 0.001 < dt < 0.03
        H = hashlib.sha256()
        for arr in [t, y, z, q]:
            a = arr.astype("<f8")
            a[np.isnan(a)] = np.nan
            H.update(a.tobytes())
        ok = (q == 0) & np.isfinite(t + y + z) & (y > 0) & (z > 0)
        return np.c_[t[ok], y[ok], z[ok]], dt, H.hexdigest()


def supplementary():
    fields = "source_id solution_type period astrometric_n_good_obs_al combination_method fluxratio fluxratio_lower fluxratio_upper".split()
    result = {}
    for tab in (
        "nss_two_body_orbit",
        "nss_two_body_orbit_supp",
        "nss_acceleration_astro_supp",
        "nss_masses",
        "nss_masses_supp",
    ):
        a = tap(
            tab, "SELECT * FROM gaiadr4." + tab + " WHERE source_id IN (" + ",".join(TARGET) + ")"
        )
        result[tab] = a[[k for k in fields if k in a]].astype(str).fillna("").to_dict("records")
    g = data(TARGET)
    p = data(TARGET, "EPOCH_PHOTOMETRY")
    result["filters"] = {
        str(k): reduce_scan(g[g.source_id == IDS["CY"]], p, corrected=k).tolist() for k in (3, 5)
    }
    return result


def aux(photo):
    import json
    import xml.etree.ElementTree as ET

    # Independent UV measurement, reddening, field and cooling-model grids.
    p = C / "galwide.json"
    if not p.exists():
        req = dict(
            service="Mast.Galex.Catalog",
            params=dict(ra=36.5058, dec=22.44582, radius=0.017),
            format="json",
            pagesize=5000,
            page=1,
        )
        r = requests.post(
            "https://mast.stsci.edu/api/v0/invoke", data=dict(request=json.dumps(req)), timeout=90
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    gal = json.loads(p.read_bytes())["data"]
    g = min(gal, key=lambda a: a["distance_arcmin"])
    assert (
        str(g["objID"]) == "6377178647808182489"
        and g["nuv_artifact"] == 0
        and g["distance_arcmin"] * 60 < 2
    )
    keys = [
        "ra",
        "dec",
        "nuv_mag",
        "nuv_magerr",
        "fuv_mag",
        "nuv_exptime",
        "fuv_exptime",
        "nuv_artifact",
        "distance_arcmin",
    ]
    out = dict(uv={k: g[k] for k in keys}, id=str(g["objID"]), wd={})
    p = download(
        C / "dust.xml",
        "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust",
        dict(locstr="36.5058 22.44582"),
        b"refPixel",
    )
    root = ET.parse(p)
    out["dust"] = [
        float(root.find(".//refPixelValue" + k).text.strip().split()[0]) for k in ("SandF", "SFD")
    ]
    out["wd_extra"] = {}
    original = ["0.60", "0.65", "0.70"]
    for m in original + ["0.45", "0.50", "0.55", "0.75", "0.80"]:
        p = download(
            C / f"model{m}.txt",
            "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_Mass_" + m,
            {},
            b"Pure-hydrogen",
        )
        lines = p.read_text().splitlines()
        for j, s in enumerate(lines):
            if "Teff" in s:
                assert [s.replace("log g", "logg").split()[k] for k in (37, 41)] == ["G3", "NUV"]
                label = lines[j - 1].split()[3]
                a = np.loadtxt(
                    lines[j + 1 : j + 1 + int(lines[j - 1].split()[0])], usecols=(0, 37, 41)
                )
                key = "wd" if m in original else "wd_extra"
                out[key][m + label] = a[a[:, 0] >= 10000].tolist()
    close = tap(
        "close",
        "select source_id,ra,dec,phot_g_mean_mag,pmra,pmdec from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',36.50580,22.44582,0.006))",
    )
    out["field"] = close.to_dict("records")
    tab = tap(
        "nss_two_body_orbit",
        "SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (" + ",".join(TARGET) + ")",
    )
    assert set(tab.source_id) == set(TARGET)
    out["nss"] = (
        tab[
            [
                "source_id",
                "solution_type",
                "period",
                "period_error",
                "eccentricity",
                "t_periastron",
                "arg_periastron",
                "pos_ascending_node",
                "inclination",
                "semi_major_axis",
                "parallax",
                "flux_factor_cms_vim",
            ]
        ]
        .astype(str)
        .fillna("")
        .to_dict("records")
    )
    b = photo[photo.source_id == TARGET[0]]
    out["zp"] = round(float(np.nanmedian(b.g_mag + 2.5 * np.log10(b.g_flux))), 6)
    return out


def pack():
    import hashlib
    import json

    from clocks import eclipses

    fetch()
    out = {"gaia": {}, "controls": {}, "prior": {}, "times": {}, "tess": {}}
    targets = packets(TARGET, data(TARGET, "EPOCH_PHOTOMETRY"))
    bh = packets(BH)
    for k, sid in IDS.items():
        arr = (targets if sid in targets else bh)[sid]
        out["gaia"][k] = [sid, arr.tolist()]
    for k in ("CY", "VP"):
        meta0 = meta(k)
        ctrl = packets(meta0.source_id.tolist())
        out["controls"][k] = [[sid, ctrl[sid].tolist()] for sid in meta0.source_id]
    for k, z, t in priors():
        out["prior"][k] = z.tolist()
        out["times"][k] = t.tolist()
    for s in SECTORS:
        d, dt, digest = tess(s)
        main = eclipses(d, dt)
        mid = np.median(main[:, [1, 3]], axis=0).mean()
        centered = d.copy()
        centered[:, 0] -= mid / 86400
        recentered = np.median(eclipses(centered, dt)[:, [1, 3]], axis=0).mean()
        out["tess"][s] = dict(
            recenter_shift=round(float(recentered), 5),
            n=len(d),
            cadence_s=round(dt * 86400),
            sha256=digest,
            blocks=[main.round(6).tolist()]
            + [eclipses(d, dt, w, l).round(6).tolist() for w, l in [(0.11, False), (0.15, True)]],
        )
    out["supplementary"] = supplementary()
    out["aux"] = aux(data(TARGET, "EPOCH_PHOTOMETRY"))
    out["raw_sha256"] = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for pat in [
            "EPOCH_ASTROMETRY*.bin",
            "EPOCH_PHOTOMETRY*.bin",
            "*pool.csv",
            "mini_agatha.zip",
            "model0.*.txt",
            "dust.xml",
            "close.csv",
            "nss_two_body_orbit*.csv",
            "nss_masses*.csv",
            "nss_acceleration_astro_supp.csv",
            "galwide.json",
        ]
        for p in sorted(C.glob(pat))
    }
    encoded = json.dumps(out, separators=(",", ":"), allow_nan=False).encode()
    Path("scans.json.gz").write_bytes(gzip.compress(encoded, mtime=0))


if __name__ == "__main__":
    pack()
