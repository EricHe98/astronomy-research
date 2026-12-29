"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/webb")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"
IDS = {"HD": "1434752727380965760", "B1": "292069737612587648", "B2": "2067948245320365184"}
USED = set()


def download(p, url, params, token, timeout=420):
    USED.add(p)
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


def tap(name, sql):
    path = C / (name + ".csv")
    query = path.with_suffix(".adql")
    if query.exists() and query.read_text(encoding="utf8") != sql:
        raise ValueError(f"Stale SQL cache for {name}. Use a fresh cache.")
    p = download(
        path,
        ESA + "tap-server/tap/sync",
        dict(REQUEST="doQuery", LANG="ADQL", QUERY=sql, FORMAT="csv"),
        b"source_id",
    )
    query.write_text(sql, encoding="utf8")
    return pd.read_csv(p, dtype={"source_id": str})


def meta(name):
    ra, de, R, g1, g2 = (261.52007, 58.65197, 11.0, 5.9, 7.3)
    sql = f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry,f.has_epoch_photometry
 FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id
 WHERE g.phot_g_mean_mag BETWEEN {g1} AND {g2} AND
 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{ra},{de},{R}))"""
    d = tap(name + "pool", sql)
    t = d[d.source_id == IDS[name]].iloc[0]
    a = d[(d.source_id != IDS[name]) & d.has_epoch_astrometry].dropna().copy()
    a["metric"] = ((a.phot_g_mean_mag - t.phot_g_mean_mag) / 0.28) ** 2 + (
        (a.bp_rp - t.bp_rp) / 0.24
    ) ** 2
    a = a.sort_values(["metric", "source_id"]).head(24)
    assert len(a) >= 16
    return a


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


def fields():
    import json

    req = {
        "service": "Mast.Caom.Filtered",
        "params": {
            "columns": "obsid,obs_id,t_min,t_max,t_exptime,sequence_number,provenance_name,target_name,dataURL",
            "filters": [
                {"paramName": "obs_collection", "values": ["TESS"]},
                {"paramName": "target_name", "values": ["198456033"]},
            ],
        },
        "format": "json",
        "pagesize": 2000,
        "page": 1,
    }
    path = download(
        C / "mast.json",
        "https://mast.stsci.edu/api/v0/invoke",
        dict(request=json.dumps(req)),
        b"COMPLETE",
    )
    rows = json.loads(path.read_bytes())["data"]
    expect = {*range(14, 27), 40, 41, *range(47, 61), *range(73, 87)}
    out = {}
    for r in rows:
        s = r["sequence_number"]
        name = (r["dataURL"] or "").split("/")[-1]
        if s not in expect or r["t_exptime"] != 120 or not name.endswith("_lc.fits"):
            continue
        assert r["target_name"] == "198456033" and r["provenance_name"] == "SPOC"
        assert s not in out
        out[s] = name
    assert set(out) == expect
    return dict(sorted(out.items()))


def tess(item):
    from hashlib import sha256

    from astropy.io import fits

    s, name = item
    url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04d}/0000/0001/9845/6033/{name}"
    p = download(C / name, url, {}, b"SIMPLE")
    with fits.open(p) as h:
        assert h[0].header["TICID"] == 198456033 and h[0].header["SECTOR"] == s
        assert h[1].header["BJDREFI"] == 2457000 and h[1].header["TIMESYS"] == "TDB"
        arr = np.array(
            [
                h[1].data[k]
                for k in ["TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR", "SAP_FLUX", "QUALITY"]
            ],
            dtype="<f8",
        ).T
    good = (arr[:, 4] == 0) & np.isfinite(arr[:, :3]).all(axis=1) & (arr[:, 2] > 0)
    z = arr[good, :4].copy()
    assert len(z) > 100 and np.all(np.diff(z[:, 0]) > 0)
    sha = sha256(z.tobytes()).hexdigest()
    for j in [1, 3]:
        m = np.nanmedian(z[:, j])
        if j == 1:
            z[:, 2] *= 1.0e6 / m
        z[:, j] = 1.0e6 * (z[:, j] / m - 1)
    return np.c_[z, np.full(len(z), s)], [name, len(arr), len(z), sha]


def light():
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(5) as th:
        z, records = zip(*th.map(tess, fields().items()))
    return np.vstack(z), records


def speeds(sid):
    from scipy.ndimage import gaussian_filter1d

    d = data([sid], "EPOCH_PARAMETERS_RVS_SINGLE").sort_values("obs_time_rv")
    f = data([sid], "EPOCH_SPECTRUM_RVS").set_index("transit_id").loc[d.transit_id]
    assert d.transit_id.is_unique and len(d) == len(f) == 50
    assert np.allclose(f.obs_time_rv, d.obs_time_rv, atol=1e-6, rtol=0)
    assert d.rv_validity_flag.all() and not f.is_contaminated.any()
    flux = np.array(list(map(vector, f.flux)))
    assert flux.shape == (50, 961)
    lam = 846 + np.arange(961) * 0.025
    # First-order Doppler shifts of the mean profile. Three Ca+Paschen
    # blends and one mostly hydrogen trough. Allow continuum slope and depth.
    v = gaussian_filter1d(np.nanmedian(flux, axis=0), 1.5)
    grad = -np.gradient(v, lam) * lam / 299792.458
    windows = [
        (lam > 846.4) & (lam < 869.6),
        *[abs(lam - c) < 1.68 for c in (850.12, 854.45, 860.05, 866.5)],
    ]
    out = [
        d.obs_time_rv + 55197.5,
        d.radial_velocity,
        d.radial_velocity_error,
        d.rad_vel_bary_corr,
        d.vbroad,
        d.vbroad_error,
    ]
    for ok in windows:
        w = lam[ok]
        M = np.c_[grad[ok], np.ones(len(w)), w - w.mean(), v[ok]]
        vals = []
        for row in flux[:, ok] - v[ok]:
            i = np.isfinite(row)
            assert i.sum() > 0.9 * len(w)
            vals.append(np.linalg.lstsq(M[i], row[i], rcond=None)[0][0])
        out.append(vals)
    return np.array(out).T


def passband():
    # MAST BOSZ 2024 R=500 ATLAS9 models (MARCS at 7250 K), solar mixture, zero microturbulence.
    base = "https://archive.stsci.edu/hlsps/bosz/bosz2024/"
    path = C.parent / "sizing45"
    path.mkdir(parents=True, exist_ok=True)
    p = download(
        path / "pass.zip",
        "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-passbands-20261218.zip",
        {},
        b"PK",
    )
    with zipfile.ZipFile(p) as z:
        band = np.loadtxt(
            io.BytesIO(
                z.read("gaia-dr4-passbands/GaiaDR4_G_GBP_GRP_Passbands/ExtPhotSystemDR4_v3.5.txt")
            )
        )
    wave = download(path / "wave", base + "wavelength_grids/bosz2024_wave_r500.txt", {}, b"500")
    x = np.loadtxt(wave) / 10  # angstrom to nm
    h = np.interp(x, band[:, 0], np.where(band[:, 1] < 2, band[:, 1], 0), left=0, right=0)
    ok = h > 0
    out = []
    for t in range(7250, 9251, 250):
        for g in [4.0, 4.5]:
            family = "mp" if t < 7500 else "ap"
            name = f"bosz2024_{family}_t{t}_g+{g:.1f}_m+0.00_a+0.00_c+0.00_v0_r500_resam.txt.gz"
            p = download(path / name, base + "r500/m+0.00/" + name, {}, b"\x1f\x8b")
            f = np.loadtxt(p)[:, 0]
            bb = x[ok] ** -5 / np.expm1(1.43877688e7 / (x[ok] * t))
            weights = x[ok] * h[ok]

            def photons(spec, shift=0):
                return np.trapezoid(spec * weights * (x[ok] / 600) ** shift, x[ok])

            out.append(
                [
                    t,
                    g,
                    *[1.0e6 * photons(f[ok], j) / t**4 for j in (0, -1, 1)],
                    1.0e25 * photons(bb) / t**4,
                ]
            )
    return np.array(out)


def build():
    import hashlib
    import json

    from coherent import normal
    from timing import compress

    target = IDS["HD"]
    pool = meta("HD")
    ids = pool.source_id.to_list()
    scans = packets([target], data([target], "EPOCH_PHOTOMETRY"))
    scans.update(packets([IDS["B1"], IDS["B2"]]))
    for j in range(0, len(ids), 6):
        scans.update(packets(ids[j : j + 6]))
    assert len(scans) == 27
    ar = {k: scans[v] for k, v in IDS.items()}
    ar.update({f"C{j}": scans[sid] for j, sid in enumerate(ids)})
    cat = {}
    for name in [
        "gaia_source",
        "nss_two_body_orbit",
        "nss_multiple_orbits",
        "nss_acceleration_astro",
        "vari_classifier_feature",
    ]:
        sql = f"select * from gaiadr4.{name} where source_id in ({','.join([*IDS.values(), *ids])})"
        frame = tap(name, sql)
        if name == "nss_two_body_orbit":
            cols = "source_id solution_type period period_error eccentricity arg_periastron t_periastron pos_ascending_node inclination inclination_error semi_major_axis semi_major_axis_error parallax gof flags".split()
            cat[name] = json.loads(frame[cols].to_json(orient="records", double_precision=12))
        elif name == "gaia_source":
            cols = "source_id ra dec phot_g_mean_mag bp_rp parallax parallax_error astrometric_gof_al ipd_frac_multi_peak".split()
            cat[name] = json.loads(frame[cols].to_json(orient="records", double_precision=12))
        else:
            cat[name] = frame.source_id.to_list()
    n = tap(
        "neighbors",
        "select source_id,ra,dec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',261.52007,58.65197,0.01)) order by phot_g_mean_mag",
    )
    assert n.iloc[0].source_id == target
    nb = tap(
        "neighbors_all",
        "select * from gaiadr4.gaia_source where source_id in (" + ",".join(n.source_id) + ")",
    )
    cat["neighbors"] = json.loads(
        nb[
            "source_id ra dec phot_g_mean_mag parallax pmra pmdec visibility_periods_used ipd_gof_harmonic_amplitude phot_g_mean_flux_over_error".split()
        ].to_json(orient="records", double_precision=12)
    )
    lightcurves, records = light()
    ar.update(
        clock=compress(lightcurves),
        sap=compress(lightcurves, 3),
        blocks=normal(lightcurves),
        rv=speeds(target),
        band=passband(),
    )
    assert all(np.isfinite(v).all() for v in ar.values())
    meta_data = dict(
        ids=IDS,
        controls=ids,
        tess=records,
        catalogue=cat,
        sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(USED)
            if p.suffix != ".fits"
        },
    )
    ar["meta"] = json.dumps(meta_data, sort_keys=True, allow_nan=False)
    np.savez_compressed(C / "rebuilt.npz", **ar)
    with np.load("observations.npz", allow_pickle=False) as ref:
        assert set(ar) == set(ref.files)
        old = json.loads(str(ref["meta"]))
        for key in ("ids", "controls", "tess"):
            assert json.loads(ar["meta"])[key] == old[key], key
        for name, rows in cat.items():

            def ordered(records):
                return sorted(json.dumps(r, sort_keys=True) for r in records)

            assert ordered(rows) == ordered(old["catalogue"][name]), name
        for key in ref.files:
            if key != "meta":
                np.testing.assert_allclose(ar[key], ref[key], rtol=1e-9, atol=2e-6, err_msg=key)
        print("Verified TESS science digests, catalogue records and numerical arrays.")
        print(
            "Different container hashes",
            [p for p, v in meta_data["sha256"].items() if old["sha256"].get(p) != v],
        )



def calibration():
    """Build only the retrospective proper-motion and optical checks."""
    from astropy.io import fits

    ids = pd.read_csv("controls.csv", dtype={"source_id": str}).source_id.tolist()
    ast = tap("dr3_motion", "select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag "
              f"from gaiadr3.gaia_source where source_id in ({','.join(ids)})")
    ast = ast.set_index("source_id").loc[ids]
    assert len(ast) == len(ids) == 25
    path = C.parent / "sizing45"
    path.mkdir(parents=True, exist_ok=True)
    files = {}
    for tag in ("mod_005", "stis_007"):
        name = f"hd158485_{tag}.fits"
        p = download(path/name, "https://ssb.stsci.edu/trds/calspec/"+name, {}, b"SIMPLE")
        assert fits.getheader(p)["TARGETID"].upper() == "HD158485"
        files[tag] = fits.getdata(p)
    # First four intervals are UV checks, the next 26 optical. IR is model only.
    edges = np.r_[np.arange(2500., 10001., 250.), 50000., 280000.]

    def integrate(w, f, edges=edges):
        cut = (w >= edges[0]-100) & (w <= edges[-1]*1.01)
        w, f = w[cut], f[cut]
        assert np.all(np.diff(w) > 0) and w[0] < edges[0] and w[-1] > edges[-1]
        out = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = np.r_[lo, w[(w > lo) & (w < hi)], hi]
            out.append(np.trapezoid(np.interp(b, w, f), b))
        return np.array(out)

    f, mod = files["stis_007"], files["mod_005"]
    good = (f["DATAQUAL"] == 1) & (f["TOTEXP"] > 0)
    obs = integrate(f["WAVELENGTH"][good], f["FLUX"][good], edges[:-2])
    obs /= integrate(mod["WAVELENGTH"], mod["FLUX"], edges[:-2])
    passband()  # ensures the official grids and DR4 response are present
    w = np.loadtxt(path/"wave")
    with zipfile.ZipFile(path/"pass.zip") as z:
        b = np.loadtxt(io.BytesIO(z.read(
            "gaia-dr4-passbands/GaiaDR4_G_GBP_GRP_Passbands/ExtPhotSystemDR4_v3.5.txt")))
    h = np.interp(w/10, b[:, 0], np.where(b[:, 1] < 2, b[:, 1], 0), left=0, right=0)
    base = "https://archive.stsci.edu/hlsps/bosz/bosz2024/r500/"
    rows = []
    for metal in (-0.25, 0.):
        for g in (4., 4.5):
            for t in range(7500, 9751, 250):
                name = f"bosz2024_ap_t{t}_g+{g:.1f}_m{metal:+.2f}_a+0.00_c+0.00_v0_r500_resam.txt.gz"
                p = download(path/name, base+f"m{metal:+.2f}/"+name, {}, b"\x1f\x8b")
                flux = np.loadtxt(p)[:, 0]
                rows.append([metal, g, t, np.trapezoid(flux*h*w, w), *integrate(w, flux)])
    out = dict(source_id=np.array(ids), dr3=ast.to_numpy(float), ratio=obs, grid=np.array(rows))
    np.savez_compressed(C/"calibration.npz", **out)
    with np.load("calibration.npz") as ref:
        np.testing.assert_array_equal(out["source_id"], ref["source_id"])
        for k in ["dr3", "ratio", "grid"]:
            np.testing.assert_allclose(out[k], ref[k], rtol=1e-9)
    print("Matched DR3 IDs, motions, CALSPEC spectrum ratios and BOSZ integrals.")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--calibration"]:
        calibration()
    elif len(sys.argv) == 1:
        build()
    else:
        raise SystemExit("usage: python3 obtain.py [--calibration]")
