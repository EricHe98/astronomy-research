"""Retrospective detector check. Only the eight released 2025 VIS nods."""

import hashlib
import subprocess

import numpy as np
from archive import C, fetch, request, roster
from astropy.io import fits
from moments import CA
from moments import C as CK


def raws():
    out = []
    for r in roster("reserve").itertuples():
        p = fetch(r)
        h = fits.getheader(p)
        ids = [h[key][:-5] for key in ("PROV1", "PROV2")]
        out.extend(ids)
    return out


def get(name):
    p = C / (name.replace(":", "_") + ".fits.Z")
    if not p.exists():
        b = request("https://dataportal.eso.org/dataPortal/file/" + name)
        assert b.startswith(b"\x1f\x9d") and len(b) > 2000000
        p.write_bytes(b)
    return p


def trace(a, b, x0):
    # Work outwards from a reference row, tracking both nods.
    d = a - b
    xy = []
    for seq in (range(1000, 1910, 20), range(980, 90, -20)):
        x = x0
        for row in seq:
            z = np.median(d[row - 10 : row + 10], axis=0)
            i = np.arange(x - 6, x + 7)
            x = i[np.argmax(z[i])]
            y = x - 19 + np.argmax(-z[x - 19 : x - 12])
            xy.append((row, x, y))
    t, x, y = np.array(xy).T
    out = []
    for center in (x, y):
        good = abs(center - x) < 21
        for j in range(5):
            p = np.polyfit(t[good] - 1000, center[good], 4)
            good = abs(np.polyval(p, t - 1000) - center) < 2
        out.append(np.polyval(p, np.arange(2000) - 1000))
    return np.array(out)


# Approximate zero-based trace rows and air wavelengths from the ESO UVES sky atlas.
# Values for unresolved blends are approximate blend centers.
R = np.array([555, 602, 648, 691, 755, 793, 877, 910, 1011, 1042, 1375, 1390, 1405, 1421, 1440])
L = np.array(
    [
        8382.40,
        8399.18,
        8415.24,
        8430.15,
        8452.27,
        8465.37,
        8493.40,
        8504.85,
        8538.69,
        8548.66,
        8655.19,
        8659.95,
        8664.90,
        8670.04,
        8675.37,
    ]
)


def spec(arm, tr):
    ix = np.arange(2000)
    j = np.rint(tr).astype(int)
    return arm[ix[:, None], j[:, None] + np.arange(-5, 6)]


def arc(s):
    centers = []
    for row in R - 500:
        ix = row + np.arange(-6, 7)
        k = ix[np.argmax(s[ix])]
        ix = k + np.arange(-3, 4)
        w = np.maximum(0, s[ix] - np.percentile(s[row - 8 : row + 9], 10))
        centers.append(np.average(ix, weights=w) + 500)
    good = np.ones(len(L), bool)
    for j in range(4):
        p = np.polyfit(np.array(centers)[good] - 1000, L[good], 2)
        res = np.polyval(p, np.array(centers) - 1000) - L
        good = abs(res) < 1.0
    return p, res, good


def unpack(p):
    # gzip reads LZW-compressed ESO FITS on Linux. Alternatively supply
    # the uncompressed file alongside .Z using the same local stem.
    dest = p.with_suffix("")
    if not dest.exists():
        buf = subprocess.run(["gzip", "-dc", str(p)], capture_output=True, check=True).stdout
        assert buf.startswith(b"SIMPLE")
        dest.write_bytes(buf)
    return dest


def extract():
    files = raws()
    assert len(set(files)) == 8
    values = []
    for j, r in enumerate(roster("reserve").itertuples()):
        frames = []
        meta = []
        for name in files[2 * j : 2 * j + 2]:
            p = unpack(get(name))
            data, h = fits.getdata(p, header=True)
            assert h["ARCFILE"] == name + ".fits" and h["ESO SEQ ARM"] == "VIS"
            assert data.shape == (2000, 1053) and r.t_min - 0.001 <= h["MJD-OBS"] <= r.t_max
            frames.append(data.astype(float))
            meta.append(
                dict(
                    file=name,
                    sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                    product=r.file,
                    mjd=h["MJD-OBS"],
                )
            )
        a, b = frames
        x, y = trace(a, b, 807)
        assert np.all((x - y)[500:1550] > 13)
        for (s, t, pos), m in zip([(a, b, x), (b, a, y)], meta):
            sky = np.median(spec(t, pos)[:, 3:-3], axis=1)
            cut = spec(s - t, pos)
            flux = [cut[:, pad : 11 - pad].sum(axis=1) for pad in (3, 2, 1, 0)]
            values.append((m, np.vstack([sky] + flux)[:, 500:1550].astype(np.int32)))
    return values


def norm(w, flux, bc):
    wb = w * (1 + bc / CK)
    v = CK * (wb[None, :] / CA[:, None] - 1)
    xr = (wb - 8540) / 150
    side = (abs(xr) < 1.06) & (np.min(abs(v), axis=0) > 1030) & (abs(wb - 8446) > 21)
    use = side
    for j in range(4):
        p = np.polyfit(xr[use], flux[use], 4)
        z = flux / np.polyval(p, xr) - 1
        use = side & (abs(z) < 3 * 1.4826 * np.median(abs(z[use])))
    return v, z


def rawscore(v, z):
    out = []
    for u in v:
        bins = np.arange(-720, 721, 60)
        med = np.array([np.median(z[abs(u - i) < 30]) for i in bins])
        cs = np.cumsum(med)
        ix = np.argmax(cs >= cs[-1] / 2)
        out.append(
            None
            if cs[-1] <= 0 or ix == 0
            else bins[ix] + 60 * ((cs[-1] / 2 - cs[ix - 1]) / (cs[ix] - cs[ix - 1]) - 0.5)
        )
    return out


def audit_nods(nods, spectra):
    bc = {h["file"]: h["bc"] for h, _ in spectra if h["group"] == "reserve"}
    results = []
    for m, data in nods:
        p, res, good = arc(data[0])
        assert good.sum() >= 13
        wave = np.polyval(p, np.arange(500, 1550) - 1000)
        v50 = {
            str(ap): rawscore(*norm(wave, flux, bc[m["product"]]))
            for ap, flux in zip([5, 7, 9, 11], data[1:])
        }
        results.append(
            dict(
                **m, sky_rms=np.sqrt(np.mean(res[good] ** 2)), used=int(good.sum()), velocities=v50
            )
        )
    assert len(results) == 8
    return results
