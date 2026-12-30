"""Can the twice-per-orbit light variation be entirely tidal?"""

import hashlib
import numpy as np
import pandas as pd
from joint import PERIODS, REF, velocity, ROOT, RADII, PRIMARY, axis, AU, DAY

PRODUCTS = {
    71038757: [
        "2019331140908 19 0164",
        "2019357164649 20 0165",
        "2022330142927 59 0248",
        "2022357055054 60 0249",
    ],
    233342788: [
        "2019226182529 15 0151",
        "2019253231442 16 0152",
        "2021204101404 41 0212",
        "2022190063128 54 0227",
        "2022217014003 55 0242",
        "2022244194134 56 0243",
        "2024030031500 75 0270",
        "2024058030222 76 0271",
        "2024196212429 81 0276",
        "2024223182411 82 0278",
        "2024249191853 83 0280",
    ],
}


def waves(t, y, p, tmax):
    # Two-day blocks. Account for intercept and slow slope, and fit the
    # fundamental and the first two overtones together. No timing adjustment.
    ph = 2 * np.pi * ((t - REF) / p - tmax)
    a = np.column_stack(
        [
            np.ones(len(t)),
            t - t.mean(),
            np.cos(ph),
            np.sin(ph),
            np.cos(2 * ph),
            np.sin(2 * ph),
            np.cos(3 * ph),
            np.sin(3 * ph),
        ]
    )
    y = 1e3 * (y / np.median(y) - 1)
    keep = np.ones(len(t), bool)
    for _ in range(4):
        b = np.linalg.lstsq(a[keep], y[keep], rcond=None)[0]
        r = y - a @ b
        keep = np.abs(r) < 5 * 1.4826 * np.median(abs(r[keep]))
    return b[2:6], sum(keep)


def extract(item):
    from astropy.io import fits
    from obtain import C, download

    tic, tag = item
    start, sector, run = tag.split()
    name = f"tess{start}-s{int(sector):04d}-{tic:016d}-{run}-s_lc.fits"
    p = download(
        C / name,
        "https://mast.stsci.edu/api/v0.1/Download/file",
        {"uri": "mast:TESS/product/" + name},
        b"SIMPLE",
    )
    i = 0 if tic == 233342788 else 3
    rv = velocity(i)[0]
    with fits.open(p) as h:
        assert int(h[0].header["TICID"]) == tic and h[0].header["SECTOR"] == int(sector)
        d = h[1].data
        hh = hashlib.sha256()
        t, flux, sap, flag = [
            np.array(d[k], "<f8")
            for k in ("TIME", "PDCSAP_FLUX", "SAP_FLUX", "QUALITY")
        ]
        for a in [t, flux, sap, flag]:
            a[np.isnan(a)] = np.nan
            hh.update(a.tobytes())
        good = (flag == 0) & np.isfinite(t + flux + sap)
        t = t[good] + 56999.5
        block = np.floor((t - t.min()) / 2)
        rows = []
        for j in np.unique(block):
            m = block == j
            if sum(m) < 750 or np.ptp(t[m]) < 1.15:
                continue
            b, k = waves(t[m], flux[good][m], PERIODS[i], rv[1])
            a, _ = waves(t[m], sap[good][m], PERIODS[i], rv[1])
            rows.append(
                [
                    i,
                    int(sector),
                    j,
                    int(sum(m)),
                    k,
                    h[1].header["CROWDSAP"],
                    *b,
                    a[2] / h[1].header["CROWDSAP"],
                    hh.hexdigest(),
                ]
            )
        return rows


def build():
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(3) as ex:
        rows = list(
            ex.map(extract, [(tic, s) for tic, tags in PRODUCTS.items() for s in tags])
        )
    cols = "star sector block n kept crowd c1 s1 c2 s2 sap_c2 digest".split()
    d = pd.DataFrame(sum(rows, []), columns=cols)
    d.to_csv(
        ROOT / "harmonics.csv", index=False, float_format="%.8g", lineterminator="\n"
    )


def seasons():
    d = pd.read_csv(ROOT / "harmonics.csv")
    rows = []
    for (i, sector), g in d.groupby(["star", "sector"]):
        rows.append(
            [
                i,
                sector,
                len(g),
                g.c2.mean(),
                g.c2.std() / np.sqrt(len(g)),
                g.s2.mean(),
                g.s2.std() / np.sqrt(len(g)),
                g.sap_c2.mean(),
                g.crowd.mean(),
            ]
        )
    return pd.DataFrame(
        rows, columns="star sector blocks real err imag quaderr sap crowd".split()
    )


def tide(i, m):
    # Flux semiamplitude divided by the limb/gravity-darkening coefficient,
    # no dilution. A pure equilibrium tide peaks near both velocity extrema.
    a = axis(PERIODS[i], PRIMARY[i], m)
    sini = velocity(i)[0][0] * DAY * PERIODS[i] / (2 * np.pi * AU * a)
    sep = a * (PRIMARY[i] + m) / m
    return 1e3 * m / PRIMARY[i] * (RADII[i] * 695700.0 / (AU * sep)) ** 3 * sini**2


def pixel_check():
    """Locate the varying light relative to LHS 1817 and its close neighbor."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from obtain import C, download, tap, cache

    q = "select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',91.3754,60.8190723,0.06))"
    pair = (
        tap(q, cache("tessfield", q, ".csv")).sort_values("phot_rp_mean_mag").iloc[:2]
    )
    assert list(pair.source_id) == ["1005873614080407296", "1005873579719940736"]
    t0 = velocity(3)[0][1]
    rows = []
    for tag in PRODUCTS[71038757]:
        start, sec, run = tag.split()
        name = f"tess{start}-s{int(sec):04d}-{71038757:016d}-{run}-s_tp.fits"
        p = download(
            C / name,
            "https://mast.stsci.edu/api/v0.1/Download/file",
            {"uri": "mast:TESS/product/" + name},
            b"SIMPLE",
        )
        with fits.open(p) as h:
            assert int(h[0].header["TICID"]) == 71038757 and h[0].header[
                "SECTOR"
            ] == int(sec)
            d = h[1].data
            good = (d["QUALITY"] == 0) & np.isfinite(
                d["TIME"] + d["POS_CORR1"] + d["POS_CORR2"]
            )
            t = d["TIME"][good] + 56999.5
            dt = (np.mean(t) - 57936.375) / 365.25 / 3.6e6
            xy = WCS(h[2].header, naxis=2).all_world2pix(
                np.c_[
                    pair.ra + dt * pair.pmra / np.cos(np.deg2rad(pair.dec)),
                    pair.dec + dt * pair.pmdec,
                ],
                0,
            )
            y, x = np.indices(h[2].data.shape)
            # Same disk of pixels, including the rival star, in all fits.
            pick = (x - xy[:, 0].mean()) ** 2 + (y - xy[:, 1].mean()) ** 2 < 3.2**2
            f = d["FLUX"][good][:, pick].astype(float)
            a = (t - REF) * 2 * np.pi / PERIODS[3] - 2 * np.pi * t0
            mtx = np.c_[
                np.ones(len(t)),
                t - t.mean(),
                np.cos(a),
                np.sin(a),
                np.cos(2 * a),
                np.sin(2 * a),
                np.cos(3 * a),
                np.sin(3 * a),
                d["POS_CORR1"][good],
                d["POS_CORR2"][good],
            ]
            blocks = np.floor((t - t.min()) / 2)
            for block in np.unique(blocks):
                use = (blocks == block) & np.isfinite(f).all(axis=1)
                if use.sum() < 750 or np.ptp(t[use]) < 1.15:
                    continue
                b = mtx[use]
                v = f[use]
                ok = np.ones(len(b), bool)
                for _ in range(4):
                    fit = np.linalg.lstsq(b[ok], v[ok], rcond=None)[0]
                    resid = (v - b @ fit).sum(axis=1)
                    ok = np.abs(resid) < 5 * 1.4826 * np.median(abs(resid[ok]))
                for xx, yy, me, c, s in zip(
                    x[pick], y[pick], fit[0], fit[4], fit[5], strict=True
                ):
                    rows.append(
                        [
                            int(sec),
                            block,
                            np.mean(t[use]),
                            *xy.ravel(),
                            xx,
                            yy,
                            me,
                            c,
                            s,
                        ]
                    )
    table = pd.DataFrame(
        rows, columns="sector block mjd tx ty nx ny x y mean_light cosine sine".split()
    )
    table.to_csv(
        ROOT / "differences.csv.gz",
        compression={"method": "gzip", "mtime": 0},
        index=False,
        float_format="%.9g",
        lineterminator="\n",
    )


def locate():
    # Shape-independent positive-core centroid of the in-phase image, then
    # compare the two halves of the blend and the two independent quadratures.
    results = []
    for sec, d in pd.read_csv(ROOT / "differences.csv.gz").groupby("sector"):
        m = d.groupby(["x", "y"], as_index=False).mean()
        pos = m[["x", "y"]].values
        t = m[["tx", "ty"]].values[0]
        n = m[["nx", "ny"]].values[0]
        pt = np.linalg.norm(pos - t, axis=1)
        pn = np.linalg.norm(pos - n, axis=1)
        co = m.cosine.to_numpy()
        si = m.sine.to_numpy()
        ctr = np.average(pos, weights=np.maximum(0, co - np.median(co)), axis=0)

        # Compare the angle in both halves. Orthogonal flux need not be positive.
        def ang(k):
            return np.degrees(np.arctan2(si[k].sum(), co[k].sum()))

        results.append(
            [
                sec,
                np.linalg.norm(t - n),
                np.linalg.norm(ctr - t),
                np.linalg.norm(ctr - n),
                ang(pt < pn),
                ang(pn <= pt),
                ang(pt < 1.1),
                ang(pt < 1.8),
                ang(pt < 4),
            ]
        )
    return np.array(results)


def extra():
    from obtain import C, download
    from astropy.io import fits
    from astropy.wcs import WCS
    import io, zipfile

    p = download(
        C / "sector73.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        {"ra": 91.3754, "dec": 60.81907, "sector": 73, "x": 13, "y": 13, "units": "px"},
        b"PK",
    )
    with zipfile.ZipFile(p) as z:
        products = [name for name in z.namelist() if name.endswith(".fits")]
        assert len(products) == 1
        raw = z.read(products[0])
    with fits.open(io.BytesIO(raw)) as h:
        assert h[0].header["SECTOR"] == 73
        d = h[1].data
        hh = hashlib.sha256()
        for key in ["TIME", "QUALITY", "FLUX"]:
            arr = np.array(d[key], "<f8")
            arr[np.isnan(arr)] = np.nan
            hh.update(arr.tobytes())
        good = (
            (d["QUALITY"] == 0)
            & np.isfinite(d["TIME"])
            & np.isfinite(d["FLUX"]).all(axis=(1, 2))
        )
        t = d["TIME"][good] + 56999.5
        assert 195 < np.median(np.diff(t)) * 86400 < 205
        dt = (np.median(t) - 57936.375) / 365.25 / 3.6e6
        pos = WCS(h[2].header, naxis=2).all_world2pix(
            [
                [
                    91.37540067 + dt * 290.2 / np.cos(np.deg2rad(60.81907)),
                    60.81907229 - dt * 788.95,
                ],
                [91.358814, 60.82069],
            ],
            0,
        )
        x0, y0 = np.round(pos[0])
        y, x = np.indices(d["FLUX"].shape[1:])
        radius = np.hypot(x - x0, y - y0)
        f = d["FLUX"][good].astype(float)
        f -= np.median(f[:, radius > 4], axis=1)[:, None, None]
        block = np.floor((t - t.min()) / 2)
        rv = velocity(3)[0][1]
        rows = []
        for j in np.unique(block):
            m = block == j
            if sum(m) < 450 or np.ptp(t[m]) < 1.15:
                continue
            for rad in [1.1, 1.8, 2.5]:
                b, k = waves(t[m], f[m][:, radius <= rad].sum(axis=1), PERIODS[3], rv)
                rows.append([j, rad, t[m].mean(), sum(m), k, *b])
        # Fit a map with the same regressors and one shared clipping mask.
        near = radius <= 3.5
        maps = []
        for j in sorted(set(r[0] for r in rows)):
            m = block == j
            a = 2 * np.pi * ((t[m] - REF) / PERIODS[3] - rv)
            b = np.c_[
                np.ones(len(a)),
                t[m] - t[m].mean(),
                np.cos(a),
                np.sin(a),
                np.cos(2 * a),
                np.sin(2 * a),
                np.cos(3 * a),
                np.sin(3 * a),
            ]
            v = f[m][:, near]
            ok = np.ones(len(b), bool)
            for _ in range(4):
                fit = np.linalg.lstsq(b[ok], v[ok], rcond=None)[0]
                r = (v - b @ fit).sum(axis=1)
                ok = abs(r) < 5 * 1.4826 * np.median(abs(r[ok]))
            maps.append(fit[4:6])
        img = np.mean(maps, axis=0)
        import json

        record = dict(
            mjd=float(np.median(t)),
            n=len(t),
            pos=pos.tolist(),
            science_sha256=hh.hexdigest(),
            blocks=np.asarray(rows, dtype=float).tolist(),
            image=np.c_[x[near], y[near], img.T].tolist(),
        )
        (ROOT / "sector73.json").write_text(
            json.dumps(record, indent=1, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )


def angle(c, s):
    return np.degrees(np.arctan2(s, c))


def reserved():
    import json

    z = json.loads((ROOT / "sector73.json").read_bytes())
    tab = pd.DataFrame(z["blocks"], columns="j rad mjd n kept c1 s1 c2 s2".split())
    angles = tab.groupby("rad")[["c2", "s2"]].mean()
    degrees = angle(angles.c2, angles.s2)
    a = tab[tab.rad == 1.8]
    half = np.array_split(a[["c2", "s2"]].values, 2)
    h = np.array([v.mean(axis=0) for v in half])
    split = angle(*h.T)
    mean = degrees.loc[1.8]
    p = np.array([2.701, 2.701 + 18.518 * (z["mjd"] - 58841.24) / 1095.10])
    er = angle(a.c2, a.s2).std() / np.sqrt(len(a))
    spread = np.ptp(degrees.to_numpy())
    s = max(3, er, spread, np.ptp(split) / 2)
    x, y, c, q = np.array(z["image"]).T
    center = np.average(np.c_[x, y], weights=np.maximum(0, c - np.median(c)), axis=0)
    dist = np.linalg.norm(center - z["pos"], axis=1)
    return dict(
        days=z["mjd"],
        n=z["n"],
        nb=len(a),
        vec=angles.values,
        angles=degrees.to_numpy(),
        halves=split,
        block=er,
        scatter=s,
        quality=bool(len(a) >= 4 and h[0, 0] * h[1, 0] > 0 and spread <= 6),
        predictions=p,
        miss=(mean - p) / s,
        offset=dist,
    )


if __name__ == "__main__":
    build()
    pixel_check()
    extra()
    print(locate())
    print(reserved())
