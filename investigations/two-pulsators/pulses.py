"""Independent Kepler light-curve reduction for the five systems selected after Gaia."""

import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

from obtain import retrieve

FOLLOW = (4471379, 9598448, 2571868, 8264543, 6509175)
ROOT = "https://stpubdata.s3.amazonaws.com/"


def products(k):
    stem = f"{k:09d}"
    prefix = f"kepler/public/lightcurves/{stem[:4]}/{stem}/"
    xml = ET.fromstring(
        retrieve(
            f"kepler-{k}.xml",
            ROOT,
            {"list-type": "2", "prefix": prefix},
            b"ListBucketResult",
        )
    )
    assert xml.findtext("{*}IsTruncated") == "false"
    path = [
        node.text
        for node in xml.findall(".//{*}Key")
        if node.text.endswith("_llc.fits")
    ]
    assert path
    return path


def part(uri):
    from astropy.io import fits

    b = retrieve(Path(uri).name, ROOT + uri, {}, b"SIMPLE")
    with fits.open(io.BytesIO(b)) as h:
        k = h[0].header["KEPLERID"]
        assert f"kplr{k:09d}-" in uri
        assert h[1].header["TIMESYS"] == "TDB" and h[1].header["BJDREFI"] == 2454833
        a = h[1].data
        t = a["TIME"].astype(float) + 4833
        flux = a["PDCSAP_FLUX"].astype(float)
        ok = (a["SAP_QUALITY"] == 0) & np.isfinite(t + flux) & (flux > 0)
        return np.c_[
            t[ok],
            flux[ok] / np.median(flux[ok]) - 1,
            np.full(ok.sum(), h[0].header["QUARTER"]),
        ]


def download(k):
    with ThreadPoolExecutor(4) as pool:
        data = np.vstack(list(pool.map(part, products(k))))
    assert np.all(np.diff(data[:, 0]) > 0)
    return data


def segments(t, y, q, f, days=12):
    # Nonoverlapping spans, common frequency set. Include a separate offset.
    ph = 2 * np.pi * (t[:, None] - 5500) * f
    a = np.c_[np.ones(len(t)), np.cos(ph), np.sin(ph)]
    mid = []
    coef = []
    for group in np.unique((t - t.min()) // days):
        i = (t - t.min()) // days == group
        if i.sum() < 280:
            continue
        b, _, _, s = np.linalg.lstsq(a[i], y[i], rcond=None)
        if s[0] / s[-1] > 40:
            continue
        mid.append([t[i].mean(), np.median(q[i]), i.sum()])
        coef.append(b[1 : len(f) + 1] - 1j * b[len(f) + 1 :])
    return np.array(mid), np.array(coef)


MIRROR = 48.939


def extract(k):
    from hashlib import sha256

    from astropy.timeseries import LombScargle
    from scipy.signal import find_peaks

    t, y, q = download(k).T
    f, p = LombScargle(t, y).autopower(
        minimum_frequency=4.0, maximum_frequency=24.464, samples_per_peak=6
    )
    ix = find_peaks(p, distance=int(0.036 / (f[1] - f[0])))[0]
    freq = f[ix[np.argsort(-p[ix])[:14]]]
    m, h = segments(t, y, q, freq)
    m2, h2 = segments(t, y, q, MIRROR - freq)
    assert np.array_equal(m, m2)
    # Record a digest of the selected input columns, independent of FITS packaging.
    raw = np.c_[t, y, q].astype("<f8").tobytes()
    return {
        "time": m,
        "freq": freq,
        "coef": h,
        "alias": h2,
        "digest": np.array(sha256(raw).hexdigest()),
    }


def modes(r, z):
    from motion import ellipse

    def load(field):
        return z[str(r.KIC) + field]

    t = load("time")[:, 0]
    f = load("freq")
    a = np.c_[np.ones(len(t)), (t - 5500) / 365.25, ellipse(t, r)[1]]

    def phase(freq, h):
        y = -np.unwrap(np.angle(h), axis=0) * 86400 / (2 * np.pi * freq)
        b = np.linalg.lstsq(a, y, rcond=None)[0]
        rms = np.std(y - a @ b, axis=0) * 2 * np.pi * freq / 86400
        return b[2], rms, y - a[:, :2] @ b[:2]

    low = phase(f, load("coef"))
    high = phase(MIRROR - f, load("alias"))
    above = high[1] < low[1]
    best, scatter, delay = [np.where(above, u, v) for u, v in zip(high, low)]
    # Retrospective quality screen on phase scatter alone. Do not require a
    # nonzero delay or select for proximity to either published axis.
    return t, np.where(above, MIRROR - f, f), best, scatter, delay, above


def report(r, z):
    t, _f, b, scatter, _y, above = modes(r, z)
    keep = scatter < 0.20
    print(r.KIC, len(t), "sign, count, median delay, min..max (s), upper aliases")
    for sign in (-1, 1):
        use = (np.sign(b) == sign) & keep
        if not use.any():
            print(sign, 0)
            continue
        u = b[use]
        print(
            sign, len(u), np.round([np.median(u), min(u), max(u)], 2), above[use].sum()
        )


if __name__ == "__main__":
    import argparse

    a = argparse.ArgumentParser()
    a.add_argument("--write", action="store_true")
    opt = a.parse_args()
    store = {}
    for k in FOLLOW:
        store.update({str(k) + name: data for name, data in extract(k).items()})
    if opt.write:
        with Path("pulses.npz").open("xb") as f:
            np.savez_compressed(f, **store)
    with np.load("pulses.npz") as z:
        for key, a in store.items():
            if key.endswith("digest"):
                assert a == z[key]
            else:
                np.testing.assert_allclose(a, z[key], rtol=0, atol=2e-9)
    print("Kepler input digests and phase coefficients match.")
