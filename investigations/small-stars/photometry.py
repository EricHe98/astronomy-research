"""Archive photometry and independent RVS check."""

import numpy as np
from obtain import C, stars, get
from concurrent.futures import ThreadPoolExecutor

KIC = 6449358
SECTORS = [14, 15, 40, 41, 54, 55, 74, 75, 81, 82]
KEPLER = "2009131105131 2009166043257 2009259160929 2009350155506 2010078095331 2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711 2013131215648".split()
SPOC = {
    14: "2019198215352-0150",
    15: "2019226182529-0151",
    40: "2021175071901-0211",
    41: "2021204101404-0212",
    54: "2022190063128-0227",
    55: "2022217014003-0242",
}


def light(s):
    from astropy.io import fits

    if s > 100:
        start, proc = SPOC[s - 100].split("-")
        key = f"mast:TESS/product/tess{start}-s{s-100:04d}-0000000138430438-{proc}-s_lc.fits"
    elif s < 0:
        key = f"mast:Kepler/url/missions/kepler/lightcurves/0064/006449358/kplr006449358-{KEPLER[-s-1]}_llc.fits"
    else:
        v = 2 if s in (74, 75) else 1
        key = f"mast:HLSP/qlp/s{s:04d}/0000/0001/3843/0438/hlsp_qlp_tess_ffi_s{s:04d}-0000000138430438_tess_v0{v}_llc.fits"
    p = get("https://mast.stsci.edu/api/v0.1/Download/file/?uri=" + key)
    with fits.open(p) as h:
        a = h[0].header
        b = h[1].header
        assert b["TIMESYS"].strip().upper() == "TDB"
        assert int(a["KEPLERID" if s < 0 else "TICID"]) == (KIC if s < 0 else 138430438)
        print(
            s,
            len(h[1].data),
            b["BJDREFI"],
            b.get("TIMEDEL"),
            b.get("CROWDSAP"),
            flush=True,
        )
        return p


def rv(spec=False):
    import gzip, zipfile, io, pandas as pd, requests

    src = stars().loc[KIC].Gaia
    params = dict(
        RETRIEVAL_TYPE="EPOCH_SPECTRUM_RVS" if spec else "EPOCH_PARAMETERS_RVS_SINGLE",
        ID=src,
        RELEASE="Gaia DR4",
        FORMAT="csv",
        DATA_STRUCTURE="DATAMODEL_GAIA",
        VALID_DATA="false",
    )
    r = requests.get(
        "https://gea.esac.esa.int/data-server/data", params=params, timeout=120
    )
    r.raise_for_status()
    b = r.content
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            names = [k for k in z.namelist() if k.endswith((".csv", ".csv.gz"))]
            assert len(names) == 1
            b = z.read(names[0])
    if b.startswith(b"\x1f\x8b"):
        b = gzip.decompress(b)
    d = pd.read_csv(io.BytesIO(b), dtype=str)
    assert set(d.source_id) == {src}
    d.to_csv(C / ("spectrum.csv" if spec else "rvs.csv"), index=False)
    print(d.shape, d.columns.tolist())


def fetch(mission):
    assert mission in ("Kepler", "TESS")
    with ThreadPoolExecutor(3) as p:
        list(p.map(light, range(-1, -19, -1) if mission == "Kepler" else SECTORS))


def bands():
    from astropy.io.votable import parse_single_table
    import requests

    out = {}
    for flag, id in [("K", "Kepler/Kepler.K"), ("T", "TESS/TESS.Red")]:
        f = C / (flag + ".xml")
        if not f.exists():
            r = requests.get(
                "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
                params={"ID": id},
                timeout=35,
            )
            r.raise_for_status()
            assert "Transmission" in r.text
            f.write_bytes(r.content)
        a = parse_single_table(f).to_table()
        out[flag] = np.array([a["Wavelength"], a["Transmission"]])
    return out


def sed():
    from extract import surface, CK

    b = bands()
    models = {}
    for t, g in [
        (3300, 5),
        (3700, 4.5),
        (3900, 4.5),
        (4200, 4.5),
        (4500, 4.5),
        (4800, 4.5),
        (5200, 4.5),
        (5500, 4.5),
        (5800, 4.5),
        (6200, 4),
        (6600, 4),
        (7000, 4),
        (7400, 4),
    ]:
        z, f = surface(t, g)
        w = np.exp(z / CK)
        k = (w > 3100) & (w < 11700)
        w, f = w[k], f[k]

        def flux(v):
            return [
                np.trapezoid(
                    np.interp(w / (1 + v / CK), w, f)
                    * w
                    * np.interp(w, x, y, left=0, right=0),
                    w,
                )
                / (1 + v / CK) ** 5
                for x, y in b.values()
            ]

        r = np.array(flux(0))
        db = (np.array(flux(-80)) - flux(80)) / r * (CK / 160.0)
        models[t] = np.r_[r, db]
    return models


def short_kepler():
    from astropy.io import fits

    p = get(
        "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0064/006449358/kplr006449358-2009322144938_slc.fits"
    )
    with fits.open(p) as h:
        assert h[0].header["KEPLERID"] == KIC and h[1].header["TIMESYS"] == "TDB"
    return p


def raw(sector):
    from astropy.io import fits

    path = (
        short_kepler()
        if sector == -30
        else next(
            C.glob(
                f"tess*-s{sector-100:04d}-*_lc.fits"
                if sector > 100
                else (
                    f"kplr006449358-{KEPLER[-sector-1]}_llc.fits"
                    if sector < 0
                    else f"hlsp_qlp_tess_ffi_s{sector:04d}*fits"
                )
            )
        )
    )
    with fits.open(path) as h:
        d = h[1].data
        t = d["TIME"].astype(float) + h[1].header["BJDREFI"] - 2454833
        if sector < 0 or sector > 100:
            y = d["SAP_FLUX"].astype(float)
            z = d["PDCSAP_FLUX"].astype(float)
            good = d["SAP_QUALITY" if sector < 0 else "QUALITY"] == 0
        else:
            y = d["SAP_FLUX"].astype(float)
            z = d["KSPSAP_FLUX" if "KSPSAP_FLUX" in d.names else "DET_FLUX"].astype(
                float
            )
            good = d["QUALITY"] == 0
        k = good & np.isfinite(t + y + z) & (y > 0) & (z > 0)
        return np.c_[t[k], y[k], z[k]]


def events(s, shift=0.0):
    t, y, z = raw(s).T
    star = stars().loc[KIC]
    n = np.rint(2 * (t - star.epoch - shift) / star.period).astype(int)
    # Primary and secondary centers, before any empirical timing shift.
    tau = 24 * (
        t - star.epoch - shift - star.period * (n / 2 + (n % 2) * 2 * star.ecw / np.pi)
    )
    result = []
    for h in np.unique(n):
        k = (n == h) & (abs(tau) < 10)
        x = tau[k]
        if (x < -4.2).sum() < 5 or (x > 4.2).sum() < 5:
            continue
        cols = []
        for a in [y[k], z[k]]:
            base = abs(x) > 4.2
            for _ in range(3):
                p = np.polyfit(x[base], a[base], 1)
                loss = 1 - a / np.polyval(p, x)
                base &= abs(loss) < max(5 * np.median(abs(loss[base])) / 0.6745, 0.0005)
            cols.append(loss)
        result.append(np.c_[np.tile([s, h], (len(x), 1)), x, *cols])
    return np.vstack(result)


def depth(data):
    s, n, t, f, g = data.T
    for j in (0, 1):
        a = data[(n % 2 == j) & (abs(t) < 0.9)]
        print(
            j,
            len(a),
            np.round(np.percentile(a[:, 3:] * 1000, [16, 50, 84], axis=0).ravel(), 3),
        )


def package():
    # Time in hours from each predicted center. Keep local-baseline loss at native
    # cadence, integer event labels, and group membership. No concatenated archive files.
    ds = [*range(-1, -19, -1), *SECTORS, *[100 + i for i in SPOC]]
    star = stars().loc[KIC]
    trials = {}
    for name, shift in [("near", 0), ("wrong", star.period / 4)]:
        all_events = []
        for s in ds:
            a = events(s, shift)
            a = a[abs(a[:, 2]) < (3.95 if name == "near" else 0.9)]
            all_events.append(a)
        trials[name] = np.vstack(all_events).astype("f4")
    trials["short"] = events(-30).astype("f4")
    trials["waves"] = waves()
    f = sed()
    trials["colour"] = np.array([[t, *v] for t, v in f.items()])
    np.savez_compressed("events", **trials)


def summarize(a):
    s, n, t, f, g = a.astype(float).T

    def one(l):
        out = []
        for j in (0, 1):
            ok = (s == l) & (n % 2 == j) & (abs(t) < 0.9)
            out.extend([len(np.unique(n[ok])), np.median(f[ok]), np.median(g[ok])])
        return [l, *out]

    return np.array([one(l) for l in sorted(set(s))])


def series(d):
    r = summarize(d["near"])
    ok = (r[:, 1] >= 2) & (r[:, 4] >= 2)
    vals = []
    for name, mask in [
        ("Kepler", r[:, 0] < 0),
        ("QLP", (r[:, 0] > 0) & (r[:, 0] < 100)),
        ("SPOC", r[:, 0] > 100),
    ]:
        rows = r[ok & mask]
        ratio = rows[:, 5:7] / rows[:, 2:4]
        z = np.median(ratio, axis=0)
        n = len(rows)
        leave = np.array([np.median(np.delete(ratio, j, 0), axis=0) for j in range(n)])
        err = np.std(leave, axis=0) * np.sqrt(n - 1)
        print(
            name,
            n,
            rows[:, 0].astype(int),
            rows[:, [1, 4]].sum(0),
            np.median(rows[:, [2, 5]], axis=0).round(6),
            z.round(6),
            err.round(6),
        )
        vals.append([*z, *err])
    print(
        "Wrong phases max absolute sector median",
        abs(summarize(d["wrong"])[:, [2, 5]]).max(),
    )
    return np.array(vals)


def waves():
    # Kepler white light, orbit-by-orbit polynomial plus four orbital harmonics.
    star = stars().loc[KIC]
    rows = []
    for s in range(-1, -19, -1):
        t, y, z = raw(s).T
        phi = (t - star.epoch) / star.period
        h = np.floor(phi + 0.25)
        w = phi - h - 0.25
        for n in np.unique(h):
            sel = (h == n) & (abs(np.mod(phi + 0.25, 0.5) - 0.25) > 0.035)
            if sel.sum() < 208 or np.ptp(w[sel]) < 0.92:
                continue
            p = 2 * np.pi * phi[sel, None] * np.arange(1, 5)
            for deg in (1, 2):
                X = np.column_stack([np.vander(w[sel], deg + 1), np.sin(p), np.cos(p)])
                for mode, f in enumerate((y, z)):
                    v = f[sel] / np.median(f[sel]) - 1
                    good = np.ones(len(v), bool)
                    for j in range(3):
                        beta = np.linalg.lstsq(X[good], v[good], rcond=None)[0]
                        r = v - X @ beta
                        good &= abs(r) < 6 * np.median(abs(r[good])) / 0.6745
                    if good.sum() > 190:
                        rows.append([s, n, deg, mode, *beta[-8:]])
    return np.asarray(rows)


def amplitudes(d):
    a = d["waves"]
    out = []
    for deg in [1, 2]:
        for mode in [0, 1]:
            z = a[(a[:, 2] == deg) & (a[:, 3] == mode)]
            vals = (
                np.array(
                    [np.median(z[z[:, 0] == s, 4:], axis=0) for s in np.unique(z[:, 0])]
                )
                * 1e6
            )
            v = vals[:, [0, 4, 5, 6]]
            print(
                deg,
                mode,
                len(z),
                "sine 1 and cos 1-3, median, quarter scatter",
                len(v),
                np.median(v, axis=0).round(2),
                np.std(v, axis=0, ddof=1).round(2),
            )
            out.append(np.median(v, axis=0))
    return np.array(out)


def rebuild():
    fetch("Kepler")
    fetch("TESS")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(light, [100 + s for s in SPOC]))
    package()
    rv()
    rv(True)
    import red

    red.make()
