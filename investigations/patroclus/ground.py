"""MPC ADES observations and historical JPL satellite-solution system predictions."""

from archive import C
import hashlib, requests, json, time, numpy as np
from astropy.time import Time
import pandas as pd


def observations():
    C.mkdir(exist_ok=True, parents=True)
    path = C / "mpc617.json"
    if not path.exists():
        r = requests.get(
            "https://data.minorplanetcenter.net/api/get-obs",
            json={"desigs": ["617"], "output_format": ["ADES_DF"]},
            timeout=100,
        )
        r.raise_for_status()
        z = r.json()[0]["ADES_DF"]
        assert len(z) > 1000
        path.write_bytes(r.content)
    return json.loads(path.read_bytes())[0]["ADES_DF"]


def jpl(code, site, jd):
    fields = f"""!$$SOF
COMMAND='{code}'
CENTER='{site}@399'
OBJ_DATA='YES'
MAKE_EPHEM='YES'
EPHEM_TYPE='OBSERVER'
QUANTITIES='1,20'
CSV_FORMAT='YES'
CAL_FORMAT='JD'
TIME_DIGITS='FRACSEC'
ANG_FORMAT='DEG'
EXTRA_PREC='YES'
TLIST=""" + "\n".join(f"'{j:.9f}'" for j in jd) + "\n!$$EOF\n"
    p = C / (
        "site-"
        + str(site)
        + "-"
        + str(code)
        + "-"
        + hashlib.sha256(fields.encode()).hexdigest()[:14]
        + ".txt"
    )
    if not p.exists():
        for k in range(5):
            try:
                r = requests.post(
                    "https://ssd.jpl.nasa.gov/api/horizons_file.api",
                    files={"input": ("batch.txt", fields)},
                    data={"format": "text"},
                    timeout=140,
                )
                r.raise_for_status()
                if "$$SOE" not in r.text:
                    raise ValueError(r.text[:230] + r.text[-230:])
                p.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError):
                if k == 4:
                    raise
                time.sleep(k * 3 + 1)
    s = p.read_text("utf8")
    rows = [
        r.strip().split(",")
        for r in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    ]
    np.testing.assert_allclose(
        np.array([r[0] for r in rows], float), jd, atol=1.2e-7, rtol=0
    )
    return np.array([r[3:6] for r in rows], float)


def select():
    a = pd.DataFrame(observations())
    assert (a.permid == "617").all()
    a = a[
        a.obstime.between("2010-01-01", "2026-12-30")
        & a["mode"].isin(["CCD", "CMO"])
        & a.deprecated.isna()
    ]
    a = a.loc[a.pos1.isna() & (a.stn != "C51")].copy()
    a["date"] = a.obstime.str[:10]
    a = a.sort_values(["obstime", "obsid"]).drop_duplicates(["obstime", "stn"])
    a = a[a.groupby("stn").date.transform("nunique") >= 25].copy()
    a["jd"] = Time(list(a.obstime), scale="utc", format="isot").jd
    return a


def reference(a):
    out = []
    for site, g in a.groupby("stn"):
        jd = g.jd.values
        z = jpl(20000617, site, jd)
        p = jpl(920000617, site, jd)
        m = jpl(120000617, site, jd)
        scale = 3.6e6 * np.array([np.cos(np.deg2rad(z[:, 1])), np.ones(len(z))]).T
        diff = (m[:, :2] - p[:, :2]) * scale
        offset = (p[:, :2] - z[:, :2]) * scale
        # DD orientation check, NOT an estimate of the mass ratio
        assert np.max(abs(offset + 0.220231 * diff)) < 0.01
        y = (g[["ra", "dec"]].values.astype(float) - z[:, :2]) * scale
        b = g[
            ["stn", "date", "jd", "obsid", "astcat", "obstime", "ra", "dec", "mode"]
        ].copy()
        b[["u", "v"]] = diff
        b[["dx", "dy"]] = y
        b[["zra", "zdec", "zau"]] = z
        out.append(b)
    return pd.concat(out)
