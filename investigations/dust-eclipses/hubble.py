"""Independent HST imaging, WFPC2/PC1, programme 12000."""

import numpy as np

Y, X = np.mgrid[-16:17, -16:17]


def transfer(v, q, radius=7, mask=True):
    V = v - np.median(v[(X**2 + Y**2 > 11**2) & (q == 0)])
    # interpolate masked isolated pixels after background removal
    if mask:
        for yy, xx in zip(*np.where((q != 0) & (X**2 + Y**2 < 100))):
            V[yy, xx] = np.median(V[[yy - 1, yy + 1, yy, yy], [xx, xx, xx - 1, xx + 1]])
    cx = cy = 0.0
    for _ in range(5):
        t = np.exp(-((X - cx) ** 2 + (Y - cy) ** 2) / 8) * V
        cx = (X * t).sum() / t.sum()
        cy = (Y * t).sum() / t.sum()
    R = np.hypot(X - cx, Y - cy)
    V *= np.clip(radius + 0.5 - R, 0, 1)
    a = np.arange(32) * np.pi / 32
    k = 2 * np.pi * 45.55 * np.arange(2, 5) / (58.93 * 18)
    uv = np.cos(a)[:, None, None] * X + np.sin(a)[:, None, None] * Y
    vis = np.abs(np.einsum("ijkm,km->ij", np.exp(1j * k[:, None, None, None] * uv), V)) / V.sum()
    return np.r_[cx, cy, V.sum(), vis.mean(1), vis[1].min(), vis[1].max()]


def observations(folder):
    from astropy.io import fits
    from obtain import download

    out = []
    for i in range(1, 10):

        def read(ext):
            name = f"ubc8010{i}m_{ext}.fits"
            path = download(
                folder / name,
                "https://mast.stsci.edu/api/v0.1/Download/file",
                dict(uri="mast:HST/product/" + name),
                b"SIMPLE",
            )
            with fits.open(path) as h:
                assert h[1].header["DETECTOR"] == 1
                return h[1].data, h[1].header, h[0].header

        a, h, meta = read("c0m")
        m, _, _ = read("c1m")
        short = i in (1, 3)
        # Native PC pixels. Dither-specific centres on the target for the
        # unsaturated exposures and the western comparison in the long ones.
        x, y = [
            (269, 276),
            (249, 351),
            (270, 276),
            (249, 351),
            (254, 353),
            (254, 353),
            (256, 358),
            (256, 358),
            (251, 356),
        ][i - 1]
        s = np.s_[y - 16 : y + 17, x - 16 : x + 17]
        assert not (m[s][13:20, 13:20] & 8).any()
        assert meta["EXPTIME"] == [7, 120, 16, 160, 160, 120, 160, 120, 120][i - 1]
        for rad in [5, 7, 10]:
            for mask in [True, False]:
                v = transfer(a[s].astype(float), m[s], rad, mask)
                out.append([i, short, rad, mask, meta["EXPTIME"], h["PHOTFLAM"], *v])
    return np.array(out)


def passbands(folder):
    """Planck continua only. DR3 G is a proxy for a broad-band scale check."""
    from astropy.io.votable import parse_single_table
    from obtain import download

    temps = np.arange(2500, 30001, 250)
    avg = []
    for fid in ["HST/WFPC2-PC.F555W", "HST/WFPC2-PC.F814W", "GAIA/GAIA3.G"]:
        path = download(
            folder / (fid.split("/")[-1] + ".vot"),
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
            dict(ID=fid),
            b"VOTABLE",
        )
        p = parse_single_table(path)
        wl = np.asarray(p.array["Wavelength"], float)
        eff = np.asarray(p.array["Transmission"], float)
        counts = wl**-4 / np.expm1(1.43877688e8 / (temps[:, None] * wl))

        def integral(b):
            return np.trapezoid(b * eff, wl, axis=-1)

        if fid.endswith(".G"):
            zp = next(float(v.value) for v in p.params if v.name == "ZeroPoint")
            # Zero point [Jy] to F_lambda [cgs per Angstrom].
            avg.append(integral(counts) / integral(zp * 1.0e-23 * 2.99792458e18 / wl))
        else:
            avg.append(integral(counts) / integral(wl))
    return np.c_[temps, avg[2] / avg[0], avg[2] / avg[1]]
