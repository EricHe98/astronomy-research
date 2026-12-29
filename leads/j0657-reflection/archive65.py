"""Archive access and the original blind velocity estimator, adapted from PR 25."""

import gzip
import hashlib
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import median_filter

iers.conf.auto_download = False
P = Path(os.environ.get("J0657_CACHE", Path(__file__).resolve().parents[2] / "data/cache/j0657"))
S = P / "spectra"
Z = P / "checks"
SID = 3101596034218137728
POS = SkyCoord(104.4979811, -5.08175495, unit="deg")
PER = 187.25150


def phase(t, p=PER):
    return ((np.asarray(t) - 59276) * 1440 / p - 0.335) % 1


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def download():
    for folder in [S, Z]:
        folder.mkdir(parents=True, exist_ok=True)
    for mjd in (59273, 59274, 59275, 59293):
        name = f"spec-015282-{mjd}-4478236038.fits"
        f = S / name
        if f.exists():
            continue
        for host in ["dev-mirror", "data", "dr20"]:
            try:
                r = requests.get(
                    f"https://{host}.sdss.org/sas/dr20/spectro/boss/redux/v6_2_1/spectra/daily/full/015XXX/015282/{mjd}/{name}",
                    timeout=(15, 70),
                )
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE")
                f.write_bytes(r.content)
                break
            except requests.RequestException:
                if host == "dr20":
                    raise
    for k in ["gaia", "gaia4"]:
        f = Z / f"J0657_{k}.csv"
        if f.exists():
            continue
        if k == "gaia":
            r = requests.post(
                "https://gea.esac.esa.int/data-server/data",
                data=dict(
                    RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                    ID=str(SID),
                    RELEASE="Gaia DR4",
                    DATA_STRUCTURE="DATAMODEL_GAIA",
                    FORMAT="csv",
                    VALID_DATA="false",
                ),
                timeout=160,
            )
        else:
            r = requests.get(
                "https://gea.esac.esa.int/tap-server/tap/sync",
                params=dict(
                    REQUEST="doQuery",
                    QUERY=f"select * from gaiadr4.gaia_source where source_id={SID}",
                    LANG="ADQL",
                    FORMAT="csv",
                ),
                timeout=160,
            )
        r.raise_for_status()
        f.write_bytes(
            gzip.decompress(r.content) if r.content.startswith(b"\x1f\x8b") else r.content
        )
    for oid in [
        411104100007125,
        1404111200012581,
        1404211200019678,
        411304100017681,
        411104100007126,
        1404111200012583,
        1404211200019682,
        411304100017688,
    ]:
        get(oid)
    for n in [6, 7, 33, 87, 111]:
        cut(n)


APO = EarthLocation.from_geodetic(-105.8203, 32.7803, 2788)
PAL = EarthLocation.from_geodetic(-116.863, 33.357, 1706)


def bjd(mjd, site, pos, scale):
    t = Time(np.asarray(mjd), format="mjd", scale=scale, location=site)
    return (t.tdb + t.light_travel_time(pos)).mjd


def get(oid):
    f = Z / (str(oid) + ".csv")
    if not f.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            params=dict(ID=str(oid), FORMAT="csv", COLLECTION="ztf_dr24"),
            timeout=(15, 85),
        )
        r.raise_for_status()
        assert r.content.startswith(b"oid,")
        f.write_bytes(r.content)
    x = pd.read_csv(f)
    assert (x.oid == oid).all()

    return x


C = 299792.458
LINES = np.array([6564.614, 4862.683, 4341.684, 4102.892])
VEL = np.arange(-1050.0, 1051.0, 15.0)
WIDTH = np.array([190, 330, 560, 900, 1400, 2100, 3150, 4600])


def read(path, row=None):
    seq = defaultdict(list)
    with fits.open(path) as h:
        obj = h[2].data[0]
        assert int(obj["SDSS_ID"]) == row.sdss_id and int(obj["CATALOGID"]) == row.CATALOGID
        assert int(obj["MJD"]) == row.MJD and int(obj["FIELD"]) == row.FIELD
        exts = h[5:]
        for ext in exts:
            a = ext.header
            s = float(a["EXPTIME"])
            mid = float(a["TAI-BEG"]) + s * 0.5
            w = 10.0 ** np.asarray(ext.data["loglam"], float)
            f = np.asarray(ext.data["flux"], float)
            iv = np.asarray(ext.data["ivar"], float)
            ok = np.isfinite(f + w + iv) & (iv > 0)
            # Keep resolved or narrow moving cores, but never resurrect zero-weight
            # samples (including interpolated COMBINEREJ pixels in 326388).
            core = np.any(abs(C * np.log(w[:, None] / LINES)) <= 500, axis=1)
            dev = f - median_filter(f, 5)
            ok &= core | (dev**2 * np.maximum(iv, 0) < 64.0)
            seq[int(a["EXPOSURE"])].append((mid, s, w[ok], f[ok], iv[ok]))
    z = []
    for num, arms in seq.items():
        t, s = arms[0][:2]
        assert all(abs(y[0] - t) < 2 and abs(y[1] - s) < 2 for y in arms)
        output = []
        for rest in LINES:
            u = []
            for _, _, w, f, iv in arms:
                k = np.abs(w / rest - 1) < 0.026
                if k.sum() < 55:
                    continue
                v = C * np.log(w[k] / rest)
                u.append((v, f[k], iv[k]))
            output.append(max(u, key=lambda y: len(y[0])) if u else None)
        z.append((t, s, num, output))
    return sorted(z)


def model(v, s):
    # A Stark-like broad profile plus a narrower core. Width selected per
    # transition and sequence. All epochs have independent continua and depths.
    r2 = (v / s) ** 2
    return 1 / (1 + r2) + 0.16 / (1 + 10 * r2)


def gain(v, f, iv, width, trial):
    iv = np.minimum(iv, np.quantile(iv, 0.975))
    X = np.stack((np.ones_like(v), v / 8000), axis=1)
    g = X.T * iv
    q = np.linalg.inv(g @ X)
    y = iv * (f - X @ (q @ (g @ f)))
    u = model(v[None, :] - trial[:, None], width)
    d = u @ g.T
    denom = (u * u) @ iv - ((d @ q) * d).sum(1)
    proj = np.minimum(u @ y, 0)
    return proj**2 / np.maximum(denom, 1e-10)


def fit(lines):
    curves = np.zeros((len(lines), 4, len(VEL)))
    widths = []
    for k in range(4):
        active = [(i, y[k]) for i, y in enumerate(lines) if y[k] is not None]
        if not active:
            widths.append(0)
            continue
        test = np.zeros((len(WIDTH), 11))
        for _, d in active:
            test += gain(*d, np.repeat(WIDTH, 11)[:, None], np.tile(VEL[::14], len(WIDTH))).reshape(
                len(WIDTH), -1
            )
        width = WIDTH[np.argmax(test.max(1))]
        widths.append(int(width))
        for i, d in active:
            curves[i, k] = gain(*d, width, VEL)
    return curves, widths


def center(g):
    j = int(np.argmax(g))
    if j < 3 or j >= len(g) - 3:
        return np.nan, np.inf
    # three point interpolation, profile curvature on a 45 km/s scale
    den = 2 * g[j] - g[j - 1] - g[j + 1]
    if den <= 0:
        return np.nan, np.inf
    vel = VEL[j] + 7.5 * (g[j + 1] - g[j - 1]) / den
    q = 2 * g[j] - g[j - 3] - g[j + 3]
    return (vel, np.sqrt(2 * 45**2 / q)) if q > 0 else (vel, np.inf)


def measure(seq):
    lines = [x[3] for x in seq]
    curves, widths = fit(lines)
    out = []
    for i, (t, s, num, _) in enumerate(seq):
        g = curves[i]
        vel, err = center(g.sum(0))
        parts = [center(x) for x in g]
        jk = [center(g.sum(0) - x)[0] for x in g]
        n = int(sum(g.max(axis=1) > 16))
        out.append(
            dict(
                t=t,
                s=s,
                exp=num,
                v=vel,
                err=err,
                lines=n,
                good=n >= 2 and err < 100 and abs(vel) < 980,
                **{f"v{k}": p[0] for k, p in enumerate(parts)},
                **{f"e{k}": p[1] for k, p in enumerate(parts)},
                **{f"omit{k}": x for k, x in enumerate(jk)},
                **{f"w{k}": x for k, x in enumerate(widths)},
            )
        )
    return out


def cut(sector):
    import io
    import zipfile

    import requests

    ra, dec = (104.4979811, -5.08175495)
    f = Z / f"J0657_tess_{sector}.fits"
    if not f.exists():
        params = dict(ra=ra, dec=dec, x=13, y=13, units="px", sector=sector)
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut", params=params, timeout=(18, 180)
        )
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as data:
            names = [k for k in data.namelist() if k.endswith(".fits")]
            assert len(names) == 1
            chunk = data.read(names[0])
            assert chunk.startswith(b"SIMPLE")
            f.write_bytes(chunk)
    return f


def science_digest(h):
    """Hash only reduction inputs. Ignore FITS creation dates, padding and history."""
    from hashlib import sha256

    from astropy.wcs import WCS

    digest = sha256()

    def add(key, vals, dtype):
        a = np.array(vals, dtype=dtype, order="C", copy=True)
        if a.dtype.kind == "f":
            a[np.isnan(a)] = np.nan
        digest.update(f"{key}:{a.dtype.str}:{a.shape}|".encode("ascii"))
        digest.update(a.tobytes())

    for key in ["TIME", "TIMECORR", "QUALITY", "FLUX"]:
        add(key, h[1].data[key], "<i8" if key == "QUALITY" else "<f8")
    hd = h[1].header
    add(
        "geometry",
        [h[0].header["SECTOR"], hd["BJDREFI"], hd["TIMEDEL"], hd["2CRV5P"], hd["1CRV5P"]],
        "<f8",
    )
    digest.update(hd["TIMESYS"].encode("ascii"))
    header = WCS(h[2].header).to_header(relax=True)
    for key in sorted(header):
        digest.update(f"{key}={header[key]}|".encode("ascii"))
    return digest.hexdigest()


def sector_data(n, clip=True):

    from astropy.coordinates import get_body_barycentric
    from astropy.io import fits
    from astropy.time import Time
    from astropy.wcs import WCS
    from scipy.special import ndtr

    f = cut(n)
    ra, dec = (104.4979811, -5.08175495)
    pos = SkyCoord(ra, dec, unit="deg")
    with fits.open(f) as h:
        assert h[0].header["SECTOR"] == n
        d = h[1].data
        hd = h[1].header
        good = (d["QUALITY"] == 0) & np.isfinite(d["TIME"] + d["TIMECORR"])
        w = WCS(h[2].header)
        x, y = w.all_world2pix([[pos.ra.deg, pos.dec.deg]], 0)[0]
        row = hd["2CRV5P"] + y
        col = hd["1CRV5P"] + x
        stats = dict(
            sector=n,
            sha=sha(f),
            science_sha256=science_digest(h),
            total=len(d),
            quality0=int(good.sum()),
            detector_row=row,
            detector_col=col,
        )
        if not (1 <= row <= 2048 and 45 <= col <= 2092):
            return stats, None
        assert hd["TIMESYS"] == "TDB" and hd["BJDREFI"] == 2457000
        dt = hd["TIMEDEL"] * 1440
        t = d["TIME"][good] - d["TIMECORR"][good] + 56999.5
        # Replace camera boresight correction by projected Earth vector.
        bc = (
            get_body_barycentric("earth", Time(t, format="mjd", scale="tdb")).xyz.value.T
            @ pos.cartesian.xyz.value
        )
        t += bc * 499.004784 / 86400
        F = d["FLUX"][good].astype(float)
    yy, xx = np.indices(F.shape[1:])
    rad = np.hypot(xx - x, yy - y)
    # Subtract a local sky estimate, retaining neighbors as an explicit limitation.
    sky = np.nanmedian(F[:, (rad > 3.5) & (rad < 5.5)], axis=1)
    aperture = rad < 2.0
    total = F[:, aperture].sum(1) - aperture.sum() * sky

    def throughput(sig):
        return np.sum(
            (
                (ndtr((xx + 0.5 - x) / sig) - ndtr((xx - 0.5 - x) / sig))
                * (ndtr((yy + 0.5 - y) / sig) - ndtr((yy - 0.5 - y) / sig))
            )[aperture]
        )

    ok = np.isfinite(total + sky)
    t, total, sky = t[ok], total[ok], sky[ok]
    groups = np.floor(t).astype(int)
    # Center on both sides: project data and each template on identical daily nuisance terms.
    pieces = []
    for g in np.unique(groups):
        i = np.where(groups == g)[0]
        if len(i) < 12:
            continue

        def regress(ix):
            base = np.column_stack(
                [np.ones(len(ix)), t[ix] - g - 0.5, sky[ix] - np.median(sky[ix])]
            )
            Q = np.linalg.qr(base, mode="reduced")[0]
            return Q, total[ix] - Q @ (Q.T @ total[ix])

        Q, res = regress(i)
        sig = 1.4826 * np.median(abs(res - np.median(res)))
        ix = i[abs(res - np.median(res)) <= 6 * sig] if clip else i
        if len(ix) < 12:
            continue
        Q, res = regress(ix)
        pieces.append((t[ix], dt, Q, res, throughput(0.8)))
    stats.update(
        used=sum(len(p[0]) for p in pieces),
        days=len(pieces),
        duration_min=dt,
        median_rate=np.median(total),
        aperture_pixels=int(aperture.sum()),
        assumed_fractions=[throughput(k) for k in [0.6, 0.8, 1.0]],
    )
    return stats, pieces


if __name__ == "__main__":
    download()
