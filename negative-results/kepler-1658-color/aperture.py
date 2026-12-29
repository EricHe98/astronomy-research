from obtain import *
from zipfile import ZipFile


def cutout(n):
    p = CACHE / f"sector{n}.fits"
    if not p.exists():
        row = catalog()[TARGET]
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            params=dict(ra=row["ra"], dec=row["dec"], sector=n, x=9, y=9, units="px"),
            timeout=125,
        )
        r.raise_for_status()
        with ZipFile(io.BytesIO(r.content)) as z:
            (f,) = [v for v in z.namelist() if v.endswith(".fits")]
            data = z.read(f)
            with fits.open(io.BytesIO(data)) as f:
                assert len(f[1].data) > 1
            p.write_bytes(data)
    with fits.open(p, memmap=False) as f:
        h = f[1].header
        d = f[1].data
        return (
            np.array(d["TIME"] + h.get("BJDREFI", 2457000)),
            d["FLUX"].astype(float),
            d["QUALITY"].copy(),
        )


from astropy.wcs import WCS


def aperture(n, radius):
    p = CACHE / f"sector{n}.fits"
    if not p.exists():
        cutout(n)
    r = catalog()[TARGET]
    with fits.open(p) as f:
        h = f[1].header
        w = WCS(f[2].header)
        col, row = w.world_to_pixel_values(float(r["ra"]), float(r["dec"]))
        dt = h["TIMEDEL"]
        d = f[1].data
        t = d["TIME"].astype("f8") + h.get("BJDREFI", 2457000)
        a = d["FLUX"].astype("f8")
        q = (d["QUALITY"] == 0) & np.isfinite(t) & np.all(np.isfinite(a), axis=(1, 2))
        x, y = np.meshgrid(np.arange(9), np.arange(9))
        rho = np.hypot(x - col, y - row)
        sky = np.median(a[q][:, rho > 4], axis=1)
        m = rho <= radius
        flux = a[q][:, m].sum(1) - sky * m.sum()
        if np.median(flux) < 10:
            return None
        dy = np.median(abs(np.diff(flux))) / 0.67449 / 2**0.5
        return (
            n,
            np.column_stack([t[q], flux, flux * 0 + dy, flux, flux * 0 + dy, flux * 0]),
            [dt, 1.0],
        )


def check():
    from verify import prototype, objects, fit, describe

    s = prototype(objects("early", "K"))
    out = []
    for radius in [1.35, 1.95, 2.55]:
        a = [aperture(i, radius) for i in [14, 41, 54, 55, 74, 75, 81, 82]]
        assert a[0] is None and all(v is not None for v in a[1:])
        for opt in [(1, False), (2, False)]:
            fitall, t = fit(a[1:], s, opt)
            out.append([radius, opt[0], *describe(fitall)[:, :2].ravel()])
    return np.array(out)
