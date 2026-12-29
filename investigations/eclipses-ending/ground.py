import numpy as np, requests, pandas as pd
from obtain import CACHE, POS

K = 5731312


def phot():
    f = CACHE / "ztf.csv"
    if not f.exists():
        x, y = POS[K]
        r = requests.get(
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            params={
                "POS": f"CIRCLE {x} {y} {2/3600}",
                "FORMAT": "csv",
                "COLLECTION": "ztf_dr24",
            },
            timeout=120,
        )
        r.raise_for_status()
        assert b"oid" in r.content[:1200]
        f.write_bytes(r.content)
    return pd.read_csv(f, dtype={"oid": str})


def sample(d):
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    site = EarthLocation.from_geodetic(-116.863, 33.357, 1706)
    x = SkyCoord(*POS[K], unit="deg")
    ok = (
        (d.catflags == 0)
        & d.filtercode.isin(["zg", "zr"])
        & np.isfinite(d.mag + d.mjd + d.magerr)
        & (d.magerr > 0)
    )
    ids = d.loc[ok].copy()
    t = Time(ids.mjd.to_numpy(), format="mjd", scale="utc", location=site)
    ids["bjd"] = (t.tdb + t.light_travel_time(x)).jd - 2400000
    return ids[["oid", "bjd", "mag", "magerr", "mjd"]].to_numpy(float)


def audit(data, orb, coef, delta=0):
    from calibrate import shift

    centres = orb[:, 0] + shift(orb[:, 0], K, coef) + delta / 1440
    oid, t, mag, err, mjd = data.T
    m = abs(t[:, None] - centres).argmin(axis=1)
    lag = 24 * (t - centres[m])
    primary = orb[m, 1] == 0
    use = primary & (abs(lag) < orb[m, 4] / 2)
    result = []
    for i in np.where(use)[0]:
        bg = (
            (oid == oid[i])
            & (abs(t - t[i]) < 40)
            & (abs(t - t[i]) > 1)
            & (abs(lag) > 3)
        )
        if bg.sum() < 10:
            continue
        b = np.median(mag[bg])
        e = max(err[i], np.median(abs(mag[bg] - b)) * 1.4826)
        result.append([int(mjd[i]), t[i], lag[i], 1000 * (mag[i] - b), 1000 * e, b])
    return use.sum(), np.array(result)


if __name__ == "__main__":
    d = sample(phot())
    r = np.load(CACHE / f"orbit{K}.npy")
    p = np.load(CACHE / f"coef{K}.npy")
    print(len(d))
    for delta in (0, -15, 15):
        n, v = audit(d, r, p, delta)
        print(delta, n, len(v))
        print(v.round(3) if delta == 0 else v[v[:, 1] > 60555].round(2))
