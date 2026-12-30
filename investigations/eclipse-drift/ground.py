from pathlib import Path
import re
from timing import DAY, EPH
import numpy as np
import pandas as pd


def ground(base):
    # Table 1 Han et al., A1 Pulley et al. 2022 and public A1 excerpt Pulley 2025
    def table(pid):
        return (base / (pid + ".txt")).read_text("utf8")

    obs = []
    for line in table("1811.08625").splitlines():
        x = line.split()
        if len(x) == 12 and x[0].startswith("20") and x[4].startswith("245"):
            obs.append(("DE", "Han18", int(x[5]), float(x[4]), float(x[7]) * DAY))
    p = table("2206.06919")
    for star, start in [("DE", "DE CVn T0"), ("RR", "RR Cae T0")]:
        for line in p.split(start)[1].splitlines()[1:]:
            m = re.findall(r"(5[89]\d{3}\.\d{5})\((\d+)\) (\d+) ", line)
            if not m:
                break
            date, err, n = m[0] if star == "DE" else m[-1]
            obs.append(
                (
                    star,
                    "Pulley22",
                    int(n),
                    2400000 + float(date),
                    int(err) * 1.0e-5 * DAY,
                )
            )
            if n in ("18877", "26723"):
                break
    for line in table("2507.06748").splitlines():
        if line.startswith("RR Cae 98"):
            d, n, s = line.split()[2:5]
            obs.append(
                ("RR", "Pulley25", int(float(n)), 2450000 + float(d), float(s) * DAY)
            )
    return pd.DataFrame(obs, columns="star paper epoch bjd err_s".split())


def offsets(d):
    return np.array(
        [
            (r.bjd - 2457000 - EPH[r.star][0] - EPH[r.star][1] * r.epoch) * DAY
            for r in d.itertuples()
        ]
    )


def red_track(pdf):
    """Extract the ground trend, not new individual epochs, from Fig. 15.
    Verify the last and first 2022 circles against the appendix. Raster
    rounding and superposed markers preclude assigning errors per point.
    """
    from pypdf import PdfReader
    from scipy.ndimage import maximum_filter
    from scipy.signal import correlate2d

    page = PdfReader(pdf).pages[8]
    pic = page["/Resources"]["/XObject"]["/R393"].get_object()
    assert (pic["/Height"], pic["/Width"]) == (997, 1526)
    pix = np.frombuffer(pic.get_data(), np.uint8).reshape(997, 1526, 3).astype(float)
    m = (pix[:, :, 0] - pix[:, :, 1]) / 255
    yy, xx = np.mgrid[-8:9, -8:9]
    q = correlate2d(m, (abs(np.hypot(xx, yy) - 6.5) < 1).astype(float), mode="same")
    y, x = np.where((maximum_filter(q, 5) == q) & (q > 58))
    return np.array(sorted(zip((x - 571.5) * 60000 / 1343, (449 - y) / 10.45)))


def hjd_to_bjd(hjd):
    from astropy.coordinates import get_body_barycentric, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from astropy.constants import c

    t = Time(np.asarray(hjd), format="jd", scale="utc")
    sky = SkyCoord(201.721963679, 45.546301596, unit="deg")
    dt = (get_body_barycentric("sun", t).xyz.T @ sky.cartesian.xyz / c).to_value(u.s)
    return t.tdb.jd + dt / 86400


def bav(base):
    from pypdf import PdfReader
    import requests

    path = base / "BAVJ_0096_8_final.pdf"
    if not path.exists():
        u = "https://www.bav-astro.eu/images/Up_Journal/" + path.name
        r = requests.get(u, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    s = PdfReader(path).pages[3].extract_text()
    matches = re.findall(r"DE\s+CVn\s+p\s+(246[0-9.]+)\s+V\s+(0\.0001)", s)
    assert len(matches) == 3
    h, errors = np.array(matches, float).T
    dates = hjd_to_bjd(h)
    e = np.rint((dates - 2457000 - EPH["DE"][0]) / EPH["DE"][1]).astype(int)
    return pd.DataFrame(
        dict(
            star="DE", paper="BAV96", epoch=e, bjd=dates, err_s=errors * DAY, hjd_utc=h
        )
    )


def tug():
    # Şimşir et al. 2026, Table 1 (doi:10.55064/tjaa.1937418), BJD TDB.
    dates = np.array([2460111.397245, 2460333.522177, 2460438.394018])
    e = np.rint((dates - 2457000 - EPH["DE"][0]) / EPH["DE"][1]).astype(int)
    return pd.DataFrame(
        dict(
            star="DE",
            paper="TUG26",
            epoch=e,
            bjd=dates,
            err_s=DAY * 1.0e-6 * np.array([44, 75, 34]),
        )
    )


def build():
    import requests
    from pypdf import PdfReader

    base = Path(__file__).resolve().parents[2] / "data/cache/eclipse-drift"
    base.mkdir(exist_ok=True, parents=True)
    for tag in ["1811.08625", "2206.06919", "2507.06748"]:
        f = base / (tag + ".pdf")
        if not f.exists():
            r = requests.get("https://arxiv.org/pdf/" + tag, timeout=100)
            r.raise_for_status()
            f.write_bytes(r.content)
        (base / (tag + ".txt")).write_text(
            "\n".join(p.extract_text() for p in PdfReader(f).pages), encoding="utf8"
        )
    return pd.concat([ground(base), bav(base), tug()], ignore_index=True), red_track(f)


if __name__ == "__main__":
    d, track = build()
    assert list(d.groupby(["star", "paper"]).size()) == [3, 29, 17, 3, 16, 4]
    d.to_csv(Path(__file__).with_name("ground.csv"), index=False, float_format="%.9f")
    np.savetxt(
        Path(__file__).with_name("trend.csv"),
        track,
        fmt="%.4f",
        delimiter=",",
        header="approximate_cycle,figure15_seconds",
    )
