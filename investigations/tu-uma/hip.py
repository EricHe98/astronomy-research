"""Reconstruct Hipparcos-2 motion relative to the same tangent point as Gaia."""

import io, zipfile, hashlib
import numpy as np, pandas as pd
from sky import YEAR, ROOT

URL = "https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true"


def scans(hip, d, path=None):
    from obtain import C

    if path is None:
        path = C / "hip.zip"
        if not path.exists():
            import requests

            C.mkdir(exist_ok=True, parents=True)
            with requests.get(URL, timeout=(30, 300), stream=True) as r:
                r.raise_for_status()
                with path.open("wb") as f:
                    for b in r.iter_content(524288):
                        f.write(b)
    with open(path, "rb") as fp:
        assert (
            hashlib.file_digest(fp, "sha256").hexdigest()
            == "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59"
        )
    with zipfile.ZipFile(path) as z:
        a = (
            z.read(f"ResRec_JavaTool_2014/H{hip//1000:03d}/H{hip:06d}.d")
            .decode()
            .splitlines()
        )
    return decode(hip, d, a)


def decode(hip, d, a):
    meta = a[6][1:].split()
    assert int(meta[0]) == hip

    s = pd.read_csv(
        io.StringIO("\n".join(a[13:])),
        sep=r"\s+",
        names="rev age par east north res err".split(),
    )
    assert len(s) == int(meta[2])
    # Correct the single orphaned geometry row in three controls. Following
    # Brandt et al. 2021, the final measurement is spurious. Find which
    # geometry deletion restores the published normal equations.
    expected = int(a[8][1:].split()[3])
    order = int(meta[4])
    assert order in (5, 7)
    if len(s) != expected:
        assert len(s) == expected + 1 and order == 5 and (s.err > 0).all()
        X = np.c_[s.east, s.north, s.par, s.east * s.age, s.north * s.age]
        r = s.res.values[:-1]
        w = s.err.values[:-1]
        scores = [
            np.linalg.norm(np.delete(X, k, axis=0).T @ (r / w**2))
            for k in range(len(s))
        ]
        k = np.argmin(scores)
        sr = s.iloc[:-1][["res", "err"]].reset_index(drop=True)
        s = s.drop(index=k).reset_index(drop=True)
        s[["res", "err"]] = sr
        print(
            "IAD", hip, "zero-based geometric row removed", k, "normal score", scores[k]
        )
    alpha, delta, plx, me, mn = map(float, a[10][1:].split()[:5])
    ra, dec = np.deg2rad([alpha, delta])
    x, y = np.deg2rad(d[["ra0", "dec0"]].iloc[0].values)
    east = np.cos(dec) * np.sin(ra - x)
    north = np.sin(dec) * np.cos(y) - np.cos(dec) * np.sin(y) * np.cos(ra - x)
    dra, ddec = np.degrees([east, north]) * 3.6e6
    # Rotation of the local tangent frame over several arcseconds.
    u = (ra - x) * np.sin(y)
    e = s.east - u * s.north
    n = s.north + u * s.east
    length = np.hypot(e, n)
    s["angle"] = np.rad2deg(np.arctan2(e, n))
    s["mjd"] = 51544.5 + YEAR * (s.age - 8.75)
    s["al"] = (
        s.res
        + s.par * plx
        + (s.age * (me * s.east + mn * s.north) + dra * e + ddec * n) / length
    )
    X = np.c_[s.east, s.north, s.par, s.east * s.age, s.north * s.age]
    if order == 7:
        assert hip == 59946
        acc = np.array(a[10][1:].split()[10:12], float)
        q = 0.5 * (s.age.values**2 - 0.81)
        X = np.c_[X, s.east * q, s.north * q]
        s["al"] += X[:, 5:] @ acc
    s["accepted"] = s.err > 0
    ok = s.accepted.values
    # Archive residuals must return zero perturbation up to printed precision.
    check = np.linalg.lstsq(
        X[ok] / s.err.values[ok, None], s.res.values[ok] / s.err.values[ok], rcond=None
    )[0]
    assert np.max(np.abs(check)) < 0.02, (hip, check)
    return s[["rev", "mjd", "par", "angle", "al", "err", "accepted"]]


def comparison(path=None):
    """Crossmatch by position without filtering on catalogue fit quality."""
    from calibrate import straight, pos
    from sky import read
    from obtain import write, C

    if path is None:
        path = C / "hip.zip"
    import re
    from scipy.spatial import cKDTree

    with open(path, "rb") as fp:
        assert (
            hashlib.file_digest(fp, "sha256").hexdigest()
            == "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59"
        )
    with zipfile.ZipFile(path) as z:
        records = []
        for f in z.namelist():
            if re.search(r"/H\d{6}\.d$", f):
                h = z.read(f).decode("ascii").splitlines()[:11]
                hip = int(h[6][1:].split()[0])
                r, de = map(float, h[10][1:].split()[:2])
                if np.isfinite(r + de):
                    records.append((hip, r, de))

        def xyz(ra, dec):
            c, s = np.deg2rad([ra, dec])
            return np.stack(
                (np.cos(c) * np.cos(s), np.sin(c) * np.cos(s), np.sin(s)), axis=-1
            )

        hipid, ra, dec = np.asarray(records).T
        tree = cKDTree(xyz(ra, dec))
        out = []
        for sid, d in read("controls").groupby("source_id"):
            e, n = pos(straight(d)) / 3.6e6
            x = d.ra0.iloc[0] + e / np.cos(np.deg2rad(d.dec0.iloc[0]))
            y = d.dec0.iloc[0] + n
            j = tree.query_ball_point(xyz(x, y), np.deg2rad(1.0 / 3600))
            if len(j) != 1:
                print("unmatched", sid, len(j))
                continue
            hid = int(hipid[j[0]])
            h = (
                z.read(f"ResRec_JavaTool_2014/H{hid//1000:03d}/H{hid:06d}.d")
                .decode()
                .splitlines()
            )

            sep = np.linalg.norm(xyz(x, y) - tree.data[j[0]]) * 206264.806
            u = decode(hid, d, h)
            out.append(u.assign(source_id=sid, hip=hid, offset=sep))
    dat = pd.concat(out, ignore_index=True)
    print(
        "groups",
        dat.source_id.nunique(),
        "accepted",
        dat.accepted.sum(),
        "all",
        len(dat),
    )
    write(dat, "matched-hip")


def export(path=None):
    from sky import read

    d = read("standards")
    h = scans(3850, d[d.source_id.str.startswith("23")], path)
    h.to_csv(
        ROOT / "standard-hip.csv",
        index=False,
        float_format="%.14g",
        lineterminator="\n",
    )
    scans(56088, read("target"), path).to_csv(
        ROOT / "hip.csv", index=False, float_format="%.16g", lineterminator="\n"
    )
    comparison(path)


if __name__ == "__main__":
    export()
