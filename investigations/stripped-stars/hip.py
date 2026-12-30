"""Independent Hipparcos-2 residuals. See van Leeuwen (2007), Brandt et al. (2021)."""

from orbit import O, ROOT, fit, model, plane, plate, ls, sky
import numpy as np
import pandas as pd

HIP = dict(zip(O, [7564, 8068, 99303, 100574, 103732, 28744, 86884, 95818]))
URL = "https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true"


def extract(names):
    import io, zipfile, hashlib
    from obtain import C, requests

    C.mkdir(parents=True, exist_ok=True)
    path = C / "hip.zip"
    if not path.exists():
        with requests.get(URL, timeout=(30, 240), stream=True) as r:
            r.raise_for_status()
            with path.with_suffix(".part").open("wb") as f:
                for piece in r.iter_content(524288):
                    f.write(piece)
            assert zipfile.is_zipfile(path.with_suffix(".part"))
            path.with_suffix(".part").replace(path)
    with path.open("rb") as inp:
        assert (
            hashlib.file_digest(inp, "sha256").hexdigest()
            == "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59"
        )
    rows = []
    with zipfile.ZipFile(path) as z:
        for name in names:
            k = f"H{HIP[name]:06d}"
            raw = (
                z.read("ResRec_JavaTool_2014/" + k[:4] + "/" + k + ".d")
                .decode()
                .splitlines()
            )
            h = raw[6][1:].split()
            n = int(h[2])
            assert h[0] == str(HIP[name]) and n == len(raw) - 13
            nb, rej = map(int, raw[8][1:].split()[-2:])
            plx = float(raw[10][1:].split()[2])
            a = pd.read_csv(
                io.StringIO("\n".join(raw[13:])),
                sep=r"\s+",
                names="rev epoch par east north res err".split(),
            )
            valid = (len(a) == nb) and (sum(a.err <= 0) == rej) and int(h[4]) == 5
            print(name, n, nb, rej, (a.err <= 0).sum(), int(h[4]), valid)
            rows.append(
                a.assign(
                    star=name,
                    hip=HIP[name],
                    catalog=plx,
                    solution=int(h[4]),
                    nobs=nb,
                    reject=rej,
                    valid=valid,
                )
            )
    return pd.concat(rows, ignore_index=True)


def transits(a, name):
    u = a.loc[(a.star == name) & (a.err > 0) & a.valid].copy()
    # Restore catalogue parallax, leave position and proper motion free about catalogue.
    u["mjd"] = 51544.5 + 365.25 * (u.epoch - 8.75)
    u["angle"] = np.degrees(np.arctan2(u.east, u.north))
    u["al"] = u.res + u.catalog * u.par
    return u


def hip_fit(a, name, axis=None, els=None):
    d = transits(a, name)
    if len(d) < 12:
        return {}
    z = model(d, name, els)
    w = 1 / d.err.values
    X = w[:, None] * plate(d)
    r = w * d.al.values
    y = fit(d, name, z=z, err=1 / w)
    out = np.linalg.lstsq(X, r, rcond=None)[0]
    y["dpar"] = out[4] - d.catalog.iloc[0]
    if axis is not None:
        for tag, amp in [("test", axis), ("reversed", -axis)]:
            u = r - w * z * amp
            b = ls(X, u)
            y[tag] = np.linalg.norm(u - X @ b) ** 2
            y[tag + "_par"] = b[4]
    return y


def export():
    extract(HIP).to_csv(
        ROOT / "hip.csv.gz",
        index=False,
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )
