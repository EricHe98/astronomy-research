from obtain import *
from astropy.io.votable import parse_single_table


def response(q):
    p = CACHE / (q.split("/")[-1] + ".xml")
    if not p.exists():
        r = requests.get(
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=" + q, timeout=40
        )
        r.raise_for_status()
        parse_single_table(io.BytesIO(r.content))
        p.write_bytes(r.content)
    tab = parse_single_table(str(p)).to_table()
    return np.array([tab["Wavelength"], tab["Transmission"]], float)


def atmos(t, g):
    p = CACHE / f"phoenixm00_{t}.fits"
    if not p.exists():
        r = requests.get(
            "https://ssb.stsci.edu/trds/grid/phoenix/phoenixm00/" + p.name, timeout=45
        )
        r.raise_for_status()
        fits.getdata(io.BytesIO(r.content))
        p.write_bytes(r.content)
    d = fits.getdata(p)
    return np.array([d["WAVELENGTH"], d[f"g{g}"]], float)


def colors():
    filters = [response("Kepler/Kepler.K"), response("TESS/TESS.Red")]
    for x, f in filters:
        print(x.min(), x.max(), f.max())

    def band(t):
        w, z = atmos(t, 35 if t >= 6000 else 45 if t >= 4000 else 50)
        assert z.max() > 0
        s = (w >= 3000) & (w <= 12000)
        u = w[s]

        def calc(f):
            l = [
                np.trapezoid(f * np.interp(u, x, y, left=0, right=0) * u, u)
                for x, y in filters
            ]
            return l[1] / l[0]

        return np.array(
            [t, calc(z[s]), calc(1 / u**5 / np.expm1(1.438777e8 / (u * t)))]
        )

    with ThreadPoolExecutor(4) as pool:
        return np.array(
            list(
                pool.map(
                    band,
                    [
                        6200,
                        6000,
                        6400,
                        4400,
                        4600,
                        4800,
                        5000,
                        5200,
                        3000,
                        3200,
                        3400,
                        3600,
                    ],
                )
            )
        )


if __name__ == "__main__":
    a = colors()
    print(a / a[0] * [6200, 1, 1])
    np.save(CACHE / "color.npy", a)
