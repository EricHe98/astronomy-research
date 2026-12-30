import requests, json, numpy as np
from astropy.time import Time
from pathlib import Path


def eph(times, center="500@399"):
    tt = Time(times, format="mjd", scale="utc")
    q = {
        "format": "json",
        "COMMAND": "'136472;'",
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "OBSERVER",
        "CENTER": "'" + center + "'",
        "QUANTITIES": "'1,20,21'",
        "ANG_FORMAT": "DEG",
        "EXTRA_PREC": "YES",
        "CAL_FORMAT": "JD",
        "CSV_FORMAT": "YES",
        "TLIST": "'" + "\n".join(f"{jd:.9f}" for jd in tt.jd) + "'",
    }
    r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=q, timeout=50)
    r.raise_for_status()
    s = r.json().get("result", r.text)
    if "$$SOE" not in s:
        raise ValueError(s[:400])
    return s


def row(times, center="500@399"):
    s = eph(times, center)
    assert "136472 Makemake" in s
    raw = [
        l.split(",") for l in s.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    ]
    # astrometric ICRF RA/Dec, observer distance (au), and light minutes
    a = np.array([[float(r[j]) for j in [0, 3, 4, 5, 7]] for r in raw])
    np.testing.assert_allclose(a[:, 0] - 2400000.5, times, atol=2.0e-8, rtol=0)
    np.testing.assert_allclose(
        a[:, 3] * 149597870.7 / 299792.458, a[:, 4] * 60, rtol=2.0e-7
    )
    tdb = Time(times, format="mjd", scale="utc").tdb.mjd
    return np.c_[times, tdb - a[:, 4] / 1440, a[:, 1:4]]


def moments():
    from obtain import images, visit, roster

    t = {}
    for group in ("early", "reserve"):
        for r in images(group):
            if r["filters"] != "F350LP" or r["t_exptime"] == 12:
                continue
            t.setdefault(visit(r), []).append(0.5 * (r["t_min"] + r["t_max"]))
    return {k: np.mean(w) for k, w in t.items()}


def webb():
    # Combined-level, public IFU visits only. Make one forecast per cube.
    from obtain import mast

    q = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "pagesize": 5000,
        "page": 1,
        "params": {
            "columns": "obsid,obs_id,target_name,t_min,t_max,t_exptime,instrument_name,filters,proposal_id,dataRights",
            "filters": [
                {"paramName": "target_name", "values": ["MAKEMAKE", "Makemake"]},
                {"paramName": "obs_collection", "values": ["JWST"]},
            ],
        },
    }
    return sorted(
        [
            r
            for r in mast(q)
            if r["instrument_name"] == "NIRSPEC/IFU"
            and r["proposal_id"] in ("1254", "9453")
            and "-o" in r["obs_id"]
            and r["dataRights"] == "PUBLIC"
        ],
        key=lambda r: r["t_min"],
    )


def wkey(r):
    return r["obs_id"].split("_")[0] + "-" + r["filters"].split(";")[-1]


if __name__ == "__main__":
    t = moments()
    print(t)
    a = row(list(t.values()))
    w = webb()
    assert len(w) == 7
    wdates = {wkey(r): 0.5 * (r["t_min"] + r["t_max"]) for r in w}
    print(wdates)
    a = np.vstack([a, row(list(wdates.values()), "500@-170")])
    t.update(wdates)
    np.savetxt(
        "geometry.csv",
        np.column_stack([list(t), a]),
        fmt="%s",
        delimiter=",",
        header="visit,received_utc_mjd,emitted_tdb_mjd,ra,dec,range_au",
        comments="",
    )
