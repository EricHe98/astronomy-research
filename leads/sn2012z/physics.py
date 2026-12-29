"""Physical comparisons with the 2019 and pre-explosion baselines."""

import numpy as np


def curves():
    # Rebin SVO photon response into 100 Angstrom intervals.
    import requests
    from astropy.table import Table

    from obtain import C

    rows = []
    for band in ["F435W", "F555W", "F814W"]:
        p = C / (band + ".xml")
        if not p.exists():
            r = requests.get(
                "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
                params={"ID": "HST/ACS_WFC." + band},
                timeout=40,
            )
            r.raise_for_status()
            p.write_bytes(r.content)
        t = Table.read(p, format="votable")
        wave = np.array(t["Wavelength"])
        w = np.array(t["Transmission"]) * np.gradient(wave) / wave
        hist = np.histogram(wave, bins=np.arange(3500, 11101, 100), weights=w)[0]
        assert hist.sum() / w.sum() > 0.999
        rows.append(hist / hist.sum())
    np.savetxt(
        "response.csv",
        np.array(rows).T,
        delimiter=",",
        fmt="%.8g",
        header="F435W,F555W,F814W",
    )


def bb(temp=20000.0, distance=33.0, av=0.33):
    # nJy per solar luminosity, Planck continuum, band extinctions per McCully 2014.
    c = 2.99792458e10
    h = 6.62607015e-27
    k = 1.380649e-16
    z = 0.007125
    nu = c / (np.arange(3550, 11100, 100) * 1e-8) * (1 + z)
    intensity = 2 * h * nu**3 / c**2 / np.expm1(h * nu / (k * temp))
    r2 = 3.828e33 / (4 * np.pi * 5.670374419e-5 * temp**4)
    flux = (1 + z) * 1e32 * np.pi * intensity * r2 / (distance * 3.08567758149e24) ** 2
    A = av * np.array([0.14, 0.11, 0.06]) / 0.11
    return flux @ np.loadtxt("response.csv", delimiter=",") * 10 ** (-0.4 * A)


if __name__ == "__main__":
    curves()
    for T in [8000, 20000, 50000, 65000]:
        y = bb(T)
        print(T, y * 1e4, y / y[1], 25 / y[1])
