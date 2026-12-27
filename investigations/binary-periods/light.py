"""Secondary retrospective check on five named systems."""

from clocks import *
import requests
from astropy.timeseries import LombScargle
from concurrent.futures import ThreadPoolExecutor

names = ["J0852+5142", "J1557+2823", "J0938+0253", "J0906+0223", "J1505+3300"]


def get(r):
    path = C / (r.name + ".csv")
    if path.exists():
        return
    for _ in range(3):
        try:
            a = requests.get(
                "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                params=dict(
                    POS=f"CIRCLE {r.ra} {r.dec} {2 / 3600}",
                    FORMAT="csv",
                    COLLECTION="ztf_dr24",
                ),
                timeout=65,
            )
            a.raise_for_status()
            if "hjd" in a.text[:500].lower():
                path.write_bytes(a.content)
                print(r.name, len(a.content))
                return
            print(r.name, a.text[:130])
        except Exception as e:
            print(r.name, str(e)[:100])


def report():
    cat = pd.read_csv(C / "targets.csv")
    rv = pd.read_csv(C / "rv.csv")
    for name in names:
        d = rv[rv.name == name]
        p = fit(d)[1][0][0]
        z = pd.read_csv(C / (name + ".csv")).query("catflags==0 and magerr<0.2")
        for band in ["zg", "zr"]:
            t = z[z.filtercode == band]
            t = t[abs(t.mag - t.mag.median()) < 0.3]
            model = LombScargle(t.hjd, t.mag, np.hypot(0.015, t.magerr))
            print(
                name,
                band,
                len(t),
                np.round(len(t) * model.power(1440 / p * np.array([1.0, 2.0])), 2),
            )


if __name__ == "__main__":
    t = pd.read_csv(C / "targets.csv")
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(get, t[t.name.isin(names)].itertuples()))

    report()
