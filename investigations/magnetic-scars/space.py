from pathlib import Path
import io, zipfile, requests
from astropy.io import fits
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/scars"


def cut(job):
    name, ra, dec, sector, n = job
    p = C / f"{name}_{sector}.fits"
    if p.exists():
        return p
    for i in range(2):
        try:
            r = requests.get(
                "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                params=dict(ra=ra, dec=dec, x=n, y=n, units="px", sector=sector),
                timeout=(18, 145),
            )
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                (k,) = [k for k in z.namelist() if k.endswith(".fits")]
                chunk = z.read(k)
                assert chunk.startswith(b"SIMPLE")
                p.write_bytes(chunk)
                print(p.name, len(chunk))
                return p
        except Exception as e:
            print(p.name, str(e)[:80])


def download():
    jobs = [
        ("wd", 124.6677, -31.1721, i, 9) for i in [7, 8, 34, 35, 61, 88, 109, 110, 111]
    ]
    with ThreadPoolExecutor(3) as e:
        list(e.map(cut, jobs))


def extract(p, ra, dec, mu, nu):
    from astropy.wcs import WCS

    with fits.open(p) as h:
        t = h[1].data["TIME"].astype(float) + 56999.5
        cube = h[1].data["FLUX"].astype(float)
        q = h[1].data["QUALITY"]
        assert h[1].header["BJDREFI"] == 2457000
        yr = (np.nanmedian(t) - 57388) / 365.25
        x, y = WCS(h[2].header).world_to_pixel_values(
            ra + mu * yr / 3.6e6 / np.cos(np.deg2rad(dec)), dec + nu * yr / 3.6e6
        )
        i = (q == 0) & np.isfinite(t) & np.isfinite(cube).all(axis=(1, 2))
        t = t[i]
        cube = cube[i]
        a, b = np.indices(cube.shape[1:])
        rr = (a - y) ** 2 + (b - x) ** 2
        psf = np.exp(-rr / (2 * 0.7**2))
        psf /= psf.sum()
        ctrl = cube[:, rr > 6]
        sky = np.median(ctrl, axis=1)
        f = (
            (cube - sky[:, None, None])[:, rr <= 3]
            @ psf[rr <= 3]
            / (psf[rr <= 3] @ psf[rr <= 3])
        )
        ref = ctrl - np.median(ctrl, axis=0)
        pc = np.linalg.svd(ref, full_matrices=False)[0][:, :3]
        med = np.median(f)
        good = abs(f - med) < 6 * 1.4826 * np.median(abs(f - med))
        frame = pd.DataFrame(
            dict(t=t, f=f, sky=sky, c1=pc[:, 0], c2=pc[:, 1], c3=pc[:, 2])
        )
        return (
            frame[good]
            .groupby(np.floor(t[good] * 6))
            .median()
            .reset_index(drop=True)
            .assign(sector=int(p.stem.split("_")[-1]))
        )


def check(d, p, epoch=57000, npc=3):
    rows = []
    vals = []
    for s, g in d.groupby("sector"):
        t = g.t.values
        z = np.c_[np.ones(len(t)), t - t.mean(), g[["c1", "c2", "c3"]].values[:, :npc]]
        a = (t - epoch) * 2 * np.pi / p
        x = np.c_[np.cos(a), np.sin(a), g.f.values]
        r = x - z @ np.linalg.lstsq(z, x, rcond=None)[0]
        w = np.std(r[:, 2])
        rows.append(r / w)
        vals.append(
            (int(s), np.round(np.linalg.lstsq(r[:, :2], r[:, 2], rcond=None)[0], 2))
        )

    def estimate(rows):
        a = np.vstack(rows)
        return np.linalg.lstsq(a[:, :2], a[:, 2], rcond=None)[0]

    u = estimate(rows)
    jk = np.array([estimate(rows[:i] + rows[i + 1 :]) for i in range(len(rows))])
    return u, np.std(jk, axis=0) * np.sqrt(len(rows) - 1), vals


def reduce(name="wd", pos=(124.668988, -31.175807, 237.736, -786.034)):
    return pd.concat([extract(p, *pos) for p in sorted(C.glob(name + "_*.fits"))])


def lines():
    root = C / "spectra"
    root.mkdir(exist_ok=True, parents=True)
    out = []
    for file in [
        "spec-103021-60380-63050395167393589.fits",
        "spec-015370-59337-4347186803.fits",
        "spec-015370-59338-4347186803.fits",
        "spec-015370-59363-4347186803.fits",
        "spec-015370-59382-4347186803.fits",
    ]:
        p = root / file
        if not p.exists():
            _, field, mjd, _ = file.split("-")
            url = ("https://data.sdss.org/sas/dr20/spectro/boss/redux/v6_2_1/"
                   f"spectra/daily/full/{field[:3]}XXX/{field}/{mjd}/{file}")
            response = requests.get(url, timeout=60)
            response.raise_for_status()
            if not response.content.startswith(b"SIMPLE") or len(response.content)%2880:
                raise ValueError(f"Incomplete spectrum {file}")
            p.write_bytes(response.content)
        name = "1214" if "103021" in file else "1729"
        with fits.open(p) as h:
            for hd in h[5:]:
                w = 10.0 ** hd.data["loglam"].astype(float)
                f = hd.data["flux"]
                iv = hd.data["ivar"]
                mid = (hd.header["TAI-BEG"] + hd.header["EXPTIME"] / 2) / 86400
                for a, b, pad in [(3910, 3990, 35), (5120, 5240, 50), (5820, 5960, 45)]:
                    if min(w) > a - pad or max(w) < b + pad:
                        continue
                    s = (w > a - pad) & (w < b + pad) & (iv > 0) & np.isfinite(f)
                    i = (w > a) & (w < b) & s
                    c = s & ~i
                    if i.sum() < 20 or c.sum() < 10:
                        continue
                    x = np.c_[np.ones(len(w)), (w - a) / (b - a)]
                    v = np.linalg.inv((x[c].T * iv[c]) @ x[c])
                    u = v @ ((x[c].T * iv[c]) @ f[c])
                    cont = x[i] @ u
                    if np.min(cont) <= 0:
                        continue
                    dw = np.gradient(w)[i]
                    grad = (dw * f[i] / cont**2) @ x[i]
                    ew = (dw * (1 - f[i] / cont)).sum()
                    sig = np.sqrt(np.sum((dw / cont) ** 2 / iv[i]) + grad @ v @ grad)
                    out.append(
                        [
                            name,
                            hd.header["EXPOSURE"],
                            mid,
                            hd.header["EXPTIME"],
                            a,
                            ew,
                            sig,
                            i.sum(),
                        ]
                    )
    z = pd.DataFrame(
        out, columns=["name", "exp", "mjd_tai", "s", "line", "ew", "se", "pixels"]
    )
    z.to_csv(C / "lines.csv", index=False)
    return z
