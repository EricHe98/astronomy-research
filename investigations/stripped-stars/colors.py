"""Retrospective color check on the inferred fraction of visible light in 28 Cyg."""

import numpy as np
import pandas as pd
from orbit import ROOT, TARGET


def export():
    from astropy.io import fits
    from astropy.io.votable import parse_single_table
    from scipy.integrate import trapezoid
    from obtain import C, download

    bands = {}
    for key, identifier in [
        ("G", "GAIA/GAIA4.G"),
        ("H", "2MASS/2MASS.H"),
        ("K", "2MASS/2MASS.Ks"),
    ]:
        path = download(
            C / f"filter{key}.xml",
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
            {"ID": identifier},
            b"Wavelength",
        )
        assert identifier.encode() in path.read_bytes()
        q = parse_single_table(str(path)).to_table()
        bands[key] = tuple(np.asarray(q[col]) for col in ["Wavelength", "Transmission"])
    bands["uv"] = (np.arange(1250.0, 1701.0, 5.0), np.ones(91))
    vega = fits.getdata(
        download(
            C / "vega.fits",
            "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits",
            {},
            b"SIMPLE",
        ),
        1,
    )
    wave, r = bands["H"]
    h0 = trapezoid(
        wave * r * np.interp(wave, vega["WAVELENGTH"], vega["FLUX"]), wave
    ) / trapezoid(wave * r, wave)
    rows = []
    for temp in [
        17000,
        20000,
        21000,
        23000,
        24000,
        25000,
        30000,
        35000,
        40000,
        45000,
        50000,
    ]:
        path = download(
            C / f"ck{temp}.fits",
            f"https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_{temp}.fits",
            {},
            b"SIMPLE",
        )
        spec = fits.getdata(path, 1)
        for g in ([35, 40] if temp < 30000 else [45, 50]):
            flam = spec[f"g{g}"]
            if not flam.max() > 0:
                continue
            row = dict(temp=temp, logg=g / 10, H0=h0)
            for key, (wave, response) in bands.items():
                f = np.interp(wave, spec["WAVELENGTH"], flam)
                row[key] = trapezoid(wave * response * f, wave) / trapezoid(
                    wave * response, wave
                )
            rows.append(row)
    pd.DataFrame(rows).to_csv(
        ROOT / "colors.csv", index=False, lineterminator="\n", float_format="%.10g"
    )


def contrast(h=0.0078, k=0.0072):
    """H and K are secondary / primary-plus-disk ratios, G is a fraction of total."""
    d = pd.read_csv(ROOT / "colors.csv")
    ratios = []
    for a in d[d.temp < 30000].itertuples():
        for b in d[d.temp >= 30000].itertuples():
            f = (b.G / a.G) / (b.H / a.H)
            uv = (b.uv / a.uv) / (b.H / a.H)
            fk = (b.G / a.G) / (b.K / a.K)
            r = h * f
            ratios.append(
                dict(
                    host=a.temp,
                    companion=b.temp,
                    g1=a.logg,
                    g2=b.logg,
                    HG=f,
                    light=r / (1 + r),
                    uv=h * uv,
                    KH=k * fk / (1 + k * fk),
                    disk=1 - r / (0.04 / 0.96),
                    g4uv=uv / f * 0.04 / 0.96,
                )
            )
    return pd.DataFrame(ratios)


def apparent():
    # Surface flux times (angular radius)^2, with Vega assigned H=0. A_H is
    # deliberately bracketed. Different epochs prevent a hard upper bound.
    grid = pd.read_csv(ROOT / "colors.csv")
    panel = grid.query("temp<30000").copy()
    for key, theta, ah in [("bright", 0.2239, 0.03), ("faint", 0.2049, 0.11)]:
        panel[key] = (
            -2.5 * np.log10(panel.H / panel.H0 * (theta / 206264806 / 2) ** 2) + ah
        )
    return panel


def summary():
    a = contrast()
    print(a.agg(["min", "max"]).T)
    print(apparent()[["temp", "logg", "bright", "faint"]])
    print(a.query("host==20000 & companion==45000").to_string(index=False))
    print("extremes", contrast(0.0064).light.min(), contrast(0.0113).light.max())


if __name__ == "__main__":
    summary()
