"""Use exposure centroids and the public TESSCut WCS. No cadence overlap between splits."""

from pathlib import Path
import numpy as np
from obtain import fits, path, digest, RA, DEC, GROUPS, monitor, C
from astropy.wcs import WCS
from clock import ROOT
import pandas as pd


def aperture(x, y, w=0.65):
    yy, xx = np.indices((13, 13))
    r = np.hypot(xx - x, yy - y)
    z = np.exp(-0.5 * (r / w) ** 2)
    z[r > 2.15] = 0
    return z / z.sum()


def obs(s):
    with fits.open(path(s), memmap=False) as h:
        sig = digest(h, s)
        head = h[1].header
        assert head["BJDREFI"] == 2457000 and head["TIMEPIXR"] == 0.5
        w = WCS(h[2].header)
        x, y = map(float, w.all_world2pix(RA, DEC, 0))
        assert 5.8 < x < 7.2 and 5.8 < y < 7.2
        info = dict(
            sector=s,
            camera=h[0].header["CAMERA"],
            ccd=h[0].header["CCD"],
            first_col=head["1CRV5P"],
            first_row=head["2CRV5P"],
            x=x,
            y=y,
            digest=sig,
        )
        d = h[1].data
        t = d["TIME"].astype(float) + 56999.5
        pix = d["FLUX"].astype(float)
        valid = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(pix).all(axis=(1, 2))
        info.update(total=len(t), finite=int(valid.sum()))
        t = t[valid]
        pix = pix[valid]
    yy, xx = np.indices((13, 13))
    rad = np.hypot(xx - x, yy - y)
    outer = rad > 3.5
    quiet = outer & (np.median(pix, axis=0) < np.median(pix[:, outer]))
    bg = np.median(pix[:, quiet], axis=1)

    # Exclude extreme backgrounds only. Retain genuine source variability.
    def robust(v):
        a = np.median(v, axis=0)
        return abs(v - a) / (1.4826 * np.median(abs(v - a), axis=0) + 1.0e-8)

    keep = robust(bg) < 12
    t = t[keep]
    pix = pix[keep] - bg[keep, None, None]
    n = round(1 / np.median(np.diff(t)) / 48)
    assert n in (1, 3, 9), n
    b = np.rint((t - t[0]) * 48 * n).astype(int) // n
    ix, g, nn = np.unique(b, return_inverse=True, return_counts=True)
    good = nn >= (n + 1) // 2

    def reb(a):
        return (
            np.add.reduceat(a, np.r_[0, np.cumsum(nn)[:-1]], axis=0)
            / nn.reshape((-1,) + (1,) * (a.ndim - 1))
        )[good]

    pix = reb(pix)
    t = reb(t)
    # Regressors reflect common light and jitter far from the source.
    p = pix[:, outer]
    p = p - np.median(p, axis=0)
    p /= np.maximum(1.0, 1.4826 * np.median(abs(p), axis=0))
    dev = np.median(abs(p), axis=1)
    ok = dev < 8
    vals, vec = np.linalg.eigh((p[ok].clip(-8, 8).T) @ p[ok].clip(-8, 8))
    pcs = p.clip(-8, 8) @ vec[:, -6:]
    pcs /= np.std(pcs[ok], axis=0)
    masks = [aperture(x, y, w) for w in (0.65, 0.37, 1.05)]
    for a in np.arange(12) * np.pi / 6:
        masks.append(aperture(x + 4 * np.cos(a), y + 4 * np.sin(a)))
    f = pix.reshape(len(t), -1) @ np.array(masks).reshape(len(masks), -1).T
    # Frame-level artifact gate, including rare excursions in the central aperture.
    ok &= robust(f[:, 0]) < 10
    info.update(
        used=int(nn[good][ok].sum()), bins=int(ok.sum()), first=t[ok][0], last=t[ok][-1]
    )
    # WCS vector per arcsecond east or north for the harmonic image check.
    info.update(
        zip(
            ["dxe", "dxn", "dye", "dyn"],
            (np.linalg.inv(w.pixel_scale_matrix) / 3600).ravel(),
        )
    )
    return t[ok], f[ok], pcs[ok], pix[ok], info


def export(sectors, name):
    times = []
    fs = []
    pcs = []
    labels = []
    header = []
    for sec in sectors:
        t, f, c, _, row = obs(sec)
        times.extend(t)
        fs.append(f - np.median(f, axis=0))
        pcs.append(c)
        labels.extend([sec] * len(t))
        header.append(row)
    np.savez_compressed(
        ROOT / (name + ".npz"),
        dt=np.rint((np.array(times) - 58000) * 1e6).astype("i8"),
        flux=np.rint(np.vstack(fs) * 1000).astype("i4"),
        pc=np.rint(np.vstack(pcs) * 1e4).astype("i4"),
        s=np.asarray(labels, "u1"),
    )
    pd.DataFrame(header).to_csv(
        ROOT / (name + ".csv"), index=False, float_format="%.12g", lineterminator="\n"
    )
    return pd.DataFrame(header)


if __name__ == "__main__":
    import sys

    key = sys.argv[1]
    assert key in ("early", "reserve")
    series = GROUPS[:2] if key == "early" else GROUPS[2:]
    print(
        export(sum(series, []), key)[
            ["sector", "finite", "used", "bins", "first", "last"]
        ].to_string(index=False)
    )


def bat():
    import hashlib

    arrays = {}
    for key, name, orbital in [
        ("her", "HerX-1", False),
        ("lmc", "LMCX-4", False),
        ("dwell", "LMCX-4", True),
    ]:
        src = monitor(name, orbital)
        with fits.open(src) as hd:
            d = hd[1].data
            h = hd[1].header
            t = d["TIME"].astype(float)
            if orbital:
                assert h["TIMESYS"] == "TT" and h["TIMEPIXR"] == 0
                t = h["MJDREFI"] + h["MJDREFF"] + (t + d["TIMEDEL"] * 0.5) / 86400
            else:
                assert h["TIMESYS"] == "MJD" and h["TIMEDEL"] == 1
            good = (d["DATA_FLAG"] == 0) & (d["ERROR"] > 0) & np.isfinite(d["RATE"])
            if key == "her":
                good &= t < 58119
            elif key == "lmc":
                good &= t < 61200
            else:
                good &= (t >= 58300) & (t < 61080)
            print(key, len(d), good.sum(), hashlib.sha256(src.read_bytes()).hexdigest())
            arrays[key] = np.c_[
                np.rint((t[good] - 58000) * 1e6),
                np.rint(d["RATE"][good] * 1e8),
                np.rint(d["ERROR"][good] * 1e8),
            ].astype("i8")
    np.savez_compressed(ROOT / "bat.npz", **arrays)


def field():
    import requests, io

    name = "vizier.cfa.harvard.edu"
    f = C / (name + ".tsv")
    if not f.exists():
        r = requests.get(
            "https://" + name + "/viz-bin/asu-tsv",
            params={
                "-source": "I/355/gaiadr3",
                "-c": f"{RA} {DEC}",
                "-c.rs": 210,
                "-out.max": 10000,
                "-out": "Source,RA_ICRS,DE_ICRS,Gmag,BPmag,RPmag",
                "Gmag": "<18.5",
            },
            timeout=90,
        )
        r.raise_for_status()
        assert b"4660300345280168192" in r.content
        f.write_bytes(r.content)
    d = pd.read_csv(
        io.StringIO(
            "\n".join(l for l in f.read_text().splitlines() if l and l[0].isdigit())
        ),
        names="id ra dec g bp rp".split(),
        sep="\t",
        na_values=[" ", "         "],
    )
    a = (d.ra - RA) * 3600 * np.cos(np.deg2rad(DEC))
    b = (d.dec - DEC) * 3600
    d = d.assign(E=a, N=b, r=np.hypot(a, b)).sort_values("r")
    assert d.id.iloc[0] == 4660300345280168192
    d[d.r < 65].to_csv(
        ROOT / "field.csv", index=False, float_format="%.10g", lineterminator="\n"
    )


def images(secs, name):
    from wavefit import timing_x, nuisance, ordinary, sides, slow, block

    x = timing_x()[:, 0]
    images = []
    for s in secs:
        t, _, c, pix, info = obs(s)
        X = np.c_[nuisance(t, c), ordinary(t), sides(t, slow(t) - x[block(s)])]
        # minus cosine at twice orbit, plus first and minus second upper cosine
        B = np.linalg.lstsq(X, pix.reshape(len(t), -1), rcond=None)[0][-20:].reshape(
            20, 13, 13
        )
        images.append(np.stack([-B[2], B[12], -B[14], -B[18]]))
    np.savez_compressed(
        ROOT / (name + "-maps.npz"),
        images=np.array(images, "f4"),
        s=np.array(secs, "u1"),
    )
