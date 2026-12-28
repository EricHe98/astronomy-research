"""Extract compact star-centered measurements and the linear detector scales."""

import csv
import hashlib
import json
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter

from assess import quality
from obtain import GROUPS, C, members


def moment(a):
    iy, ix = np.mgrid[: a.shape[0], : a.shape[1]]
    y, x = 46 + np.array(
        np.unravel_index(gaussian_filter(a, 1.2)[46:83, 46:83].argmax(), (37, 37))
    )
    for _ in range(10):
        w = np.exp(-((ix - x) ** 2 + (iy - y) ** 2) / (2 * 1.9**2)) * a
        x = np.sum(w * ix) / w.sum()
        y = np.sum(w * iy) / w.sum()
    return x, y


def extract(f):
    path = C / f
    with fits.open(path) as h:
        head = h[0].header
        hdr = h["SCI"].header
        assert head["FILTER"] == "F656N" and hdr["BUNIT"] == "ELECTRONS"
        assert head["ROOTNAME"].lower() == f[:9]
        mat = (
            np.array([[hdr[a + b] for b in ("1", "2")] for a in ("CD1_", "CD2_")])
            * 3.6e6
        )
        assert -1650 < np.linalg.det(mat) < -1480
        t = head["EXPTIME"]
        y0, x0 = np.array(h["SCI"].data.shape) // 2
        s = np.s_[y0 - 64 : y0 + 65, x0 - 64 : x0 + 65]
        a = h["SCI"].data[s].astype(float)
        e = h["ERR"].data[s].astype(float)
        q = h["DQ"].data[s].astype(int)
        y, x = np.mgrid[-64:65, -64:65]
        sky = np.median(a[(x * x + y * y > 48**2) & (q == 0)])
        a -= sky
        xx, yy = moment(np.maximum(a, 0))
        i, j = round(yy), round(xx)
        assert abs(yy - 64) < 32 and abs(xx - 64) < 32, (f, xx, yy)
        r = np.hypot(x + 64 - xx, y + 64 - yy)
        aper = r < 30
        flux = a[aper].sum() / t
        s = np.s_[i - 11 : i + 12, j - 11 : j + 12]
        book = {
            "file": f,
            "sha": hashlib.sha256(path.read_bytes()).hexdigest(),
            "mjd": head["EXPSTART"],
            "t": t,
            "angle": head["PA_V3"],
            "photflam": hdr["PHOTFLAM"],
            "sky": sky,
            "x": xx + x0 - 64,
            "y": yy + y0 - 64,
            "rate": flux,
            "sat": int(np.count_nonzero((q[aper] & 256) != 0)),
        }
        return [a[s] / t, e[s] / t, q[s].astype(np.uint16), mat, [xx - j, yy - i]], book


def save(g):
    m = []
    rows = []
    for v in GROUPS[g]:
        for name in members(v):
            x, row = extract(name)
            row["visit"] = v
            rows.append(row)
            m.append(x)
    values = dict(
        zip(
            ["rate", "err", "dq", "cd", "xy"],
            map(np.array, zip(*m, strict=True)),
            strict=True,
        )
    )
    np.savez_compressed(C / (g + ".npz"), **values)
    (C / (g + ".json")).write_text(json.dumps(rows, allow_nan=False), encoding="utf8")
    print(g, len(m), sum(i["t"] for i in rows), flush=True)


def bundle():
    rows = []
    data = []
    for group in GROUPS:
        rows.extend(
            [
                dict(v, group=group)
                for v in json.loads((C / (group + ".json")).read_text())
            ]
        )
        with np.load(C / (group + ".npz")) as f:
            data.append(dict(f))
    arrays = {k: np.concatenate([v[k] for v in data]) for k in data[0]}
    assert len(rows) == len(arrays["rate"]) == 666
    assert len({r["file"] for r in rows}) == len(rows)
    for r, ok in zip(rows, quality(arrays["rate"]), strict=True):
        r["used"] = int(ok)
    with open("ledger.csv", "w", encoding="utf8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed("stamps.npz", **arrays)


if __name__ == "__main__":
    for g in sys.argv[1:] or GROUPS:
        if g != "--bundle":
            save(g)
    bundle()
