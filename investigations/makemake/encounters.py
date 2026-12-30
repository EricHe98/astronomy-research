import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from orbit import basis, plane, orbit, T0, tilt
from scipy.interpolate import CubicSpline


def build():
    # Geocentric observer at reception, Sun and dwarf planet at emission.
    import requests

    t = Time("2004-01-01").mjd + np.arange(915) * 10

    def chunk(t):
        u = Time(t, format="mjd", scale="utc")
        q = {
            "format": "json",
            "COMMAND": "'136472;'",
            "OBJ_DATA": "NO",
            "MAKE_EPHEM": "YES",
            "EPHEM_TYPE": "OBSERVER",
            "CENTER": "'500@399'",
            "QUANTITIES": "'1,20,21'",
            "ANG_FORMAT": "DEG",
            "EXTRA_PREC": "YES",
            "CAL_FORMAT": "JD",
            "CSV_FORMAT": "YES",
            "START_TIME": f"'JD{u.jd[0]}'",
            "STOP_TIME": f"'JD{u.jd[-1]}'",
            "STEP_SIZE": "'10 d'",
        }
        r = requests.get(
            "https://ssd.jpl.nasa.gov/api/horizons.api", params=q, timeout=90
        )
        r.raise_for_status()
        raw = r.json()["result"]
        assert "136472 Makemake" in raw and "$$SOE" in raw
        kk = [
            l.split(",")
            for l in raw.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
        ]
        a = np.array([[float(l[j]) for j in [0, 3, 4, 5, 7]] for l in kk])
        np.testing.assert_allclose(a[:, 0] - 2400000.5, t, atol=2e-8, rtol=0)
        return np.c_[t, u.tdb.mjd - a[:, 4] / 1440, a[:, 1:4]]

    g = chunk(t)
    sun = get_body_barycentric(
        "sun", Time(g[:, 1], format="mjd", scale="tdb")
    ).xyz.value.T
    earth = get_body_barycentric(
        "earth", Time(g[:, 0], format="mjd", scale="utc")
    ).xyz.value.T
    u = basis(g[:, 2], g[:, 3])[2]
    s = earth - sun + g[:, 4, None] * u
    s /= np.linalg.norm(s, axis=1)[:, None]
    np.savez_compressed("sightlines.npz", g=g, u=u, s=s)


def curves():
    with np.load("sightlines.npz") as d:
        g = d["g"]
        # Smooth angular coordinates. UTC leaps affect the interpolated arrival
        # time by <=1.1 s near a leap, irrelevant for hour-scale searches.
        return CubicSpline(g[:, 1], np.c_[g[:, 0], d["u"], d["s"]], extrapolate=False)


def minima(v, grid, t, solar):
    # Vectorized local quadratic minimization in emission TDB
    # initialized a quarter-period from the line of nodes.
    def curve(t):
        pos = tilt(v, np.asarray(t)) if len(v) > 7 else orbit(v, t)
        a = grid(t)[..., 4:7] if solar else grid(t)[..., 1:4]
        return np.sum(np.cross(pos, a) ** 2, axis=-1)

    x = t
    for dx in [0.5, 0.05, 0.005, 0.0005]:
        a, b, c = curve(x - dx), curve(x), curve(x + dx)
        x = x + dx * 0.5 * (a - c) / (a + c - 2 * b)
    return grid(x)[..., 0], np.sqrt(curve(x)), x


def schedule(v, grid, low=53010.0, high=62130.0):
    a, p, phi = v[:3]
    k = np.arange(
        np.ceil(2 * ((low - T0) / p + phi / (2 * np.pi) - 0.25)),
        2 * ((high - T0) / p + phi / (2 * np.pi) - 0.25),
        dtype=int,
    )
    t = (0.25 + 0.5 * k - phi / (2 * np.pi)) * p + T0
    return np.column_stack(
        [k % 2, *minima(v, grid, t, False)[:2], *minima(v, grid, t, True)[:2]]
    )


def build_log():
    # Published mean UTC decimal days are lost in the A10 VizieR date field.
    import io, re, csv, requests
    from pypdf import PdfReader

    r = requests.get("https://arxiv.org/pdf/1904.03679v1", timeout=40)
    r.raise_for_status()
    lines = [
        s
        for p in PdfReader(io.BytesIO(r.content)).pages[-2:]
        for s in p.extract_text().splitlines()
    ]
    out = []
    for line in lines:
        if not re.match(r"20\d\d \d\d \d\d\.\d\d", line):
            continue
        year, m, dayfrac, ds, de, phase, lam, lat, mag, err, filt, dur, site = (
            line.split(maxsplit=12)
        )
        day, frac = dayfrac.split(".")
        utc = Time(f"{year}-{m}-{day}").mjd + float("0." + frac)
        out.append([f"{utc:.2f}", site, filt, dur if dur[0].isdigit() else "", err])
    assert len(out) == 76
    with open("photometry.csv", "w", newline="", encoding="ascii") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["mean_mjd", "site", "filter", "hours", "error_mag"])
        w.writerows(out)


def sight(grid, t):
    z = grid(t)
    return z[..., 1:4], z[..., 4:7]


def zero(v, grid):
    from scipy.optimize import brentq

    def f(t):
        a, b = plane(v[3], v[4])
        pole = np.cross(a, b)
        if len(v) > 7:
            w = np.linalg.norm(v[7:])
            ang = w * (t - T0) / 365.25
            if w:
                pole = pole * np.cos(ang) + (a * v[7] + b * v[8]) * np.sin(ang) / w
        return pole @ sight(grid, t)[1]

    return grid(brentq(f, 53020, 62120))[0]


def event(v, grid, at=57079.66):
    return np.r_[
        minima(v, grid, at, False)[:2], minima(v, grid, at, True)[:2], zero(v, grid)
    ]


def seasons(v, grid, r=800):
    w = schedule(v, grid)
    out = []
    for i in (1, 3):
        a = w[w[:, i + 1] < r, i]
        out.append((len(a), a[0], a[-1]))
    return np.array(out)


def log_test(w, r=800):
    # Approximate each interval with circular speed at conjunction.
    # Entries without a recorded span get a midpoint test only.
    import csv

    with open("photometry.csv") as f:
        rows = list(csv.DictReader(f))
    a = np.array([float(z["mean_mjd"]) for z in rows])
    span = np.array([float(z["hours"] or 0) for z in rows])
    j = np.argmin(abs(a[:, None] - w[:, 1]), axis=1)
    d = w[j]
    speed = 2 * np.pi * 23038 / (18.04318 * 24)

    def hits(t, b):
        half = np.sqrt(np.maximum(r * r - b * b, 0.0)) / speed
        return (b < r) & (abs(t - a) * 24 < half + span / 2)

    return a, span, d, hits(d[:, 1], d[:, 2]), hits(d[:, 3], d[:, 4])


def overlap(b, r=85, R=715):
    # Area obscured / primary disc for a uniform circle.
    b = np.maximum(np.asanyarray(b), 0.001)
    x = (b * b + R * R - r * r) / (2 * b)
    y = np.sqrt(np.maximum(0, R * R - x * x))
    return (
        R * R * np.arccos(np.clip(x / R, -1, 1))
        + r * r * np.arccos(np.clip((b - x) / r, -1, 1))
        - b * y
    ) / (np.pi * R * R)


def draws(v, cov, grid, n=512):
    # Draw each orbit once for all dates. Preserve both phase correlations
    # and the cross-correlation between solar and terrestrial impact.
    rng = np.random.default_rng(260215)
    x = rng.multivariate_normal(v, cov, n, method="cholesky")
    z = np.array([event(a, grid) for a in x])
    return x, z


def calendar(pars, grid):
    w = np.stack([schedule(v, grid, 54500, 58480) for v in pars])
    assert np.all(w[:, :, 0] == w[0, :, 0]) and np.max(np.ptp(w[:, :, 1], axis=0)) < 2
    return w


def export(v, pars, grid, output):
    import csv

    # This optional working list includes misses as well as close approaches.
    w = calendar(pars, grid)
    z = schedule(v, grid, 54500, 58480)
    with open(output, "w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "near_side",
                "view",
                "mjd_utc",
                "p025_mjd",
                "p975_mjd",
                "impact_km",
                "p025_km",
                "p975_km",
                "fraction_under_800km",
            ]
        )
        for j, row in enumerate(z):
            for i, label in [(1, "Earth"), (3, "Sun")]:
                writer.writerow(
                    [
                        int(row[0]),
                        label,
                        round(row[i], 5),
                        *np.percentile(w[:, j, i], [2.5, 97.5]).round(5),
                        round(row[i + 1], 1),
                        *np.percentile(w[:, j, i + 1], [2.5, 97.5]).round(1),
                        np.mean(w[:, j, i + 1] < 800),
                    ]
                )


if __name__ == "__main__":
    build()
    build_log()
