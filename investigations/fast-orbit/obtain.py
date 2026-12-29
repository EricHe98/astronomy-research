"""Retrieve the two independent monitor products and check their time conventions."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import io, gzip, hashlib, time, requests
import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/fast-orbit"
NS = "https://gammaray.nsstc.nasa.gov/gbm/science/pulsars/"
SW = "https://swift.gsfc.nasa.gov/results/transients/"


def get(url):
    C.mkdir(parents=True, exist_ok=True)
    path = C / url.rsplit("/", 1)[-1]
    for i in range(4):
        try:
            if path.exists():
                b = path.read_bytes()
            else:
                r = requests.get(
                    url if i % 2 == 0 else url.replace("nsstc", "msfc"),
                    timeout=(12, 60),
                )
                r.raise_for_status()
                b = r.content
            raw = gzip.decompress(b) if b.startswith(b"\x1f\x8b") else b
            assert raw.startswith(b"SIMPLE")
            h = fits.open(io.BytesIO(raw), memmap=False)
            assert h[1].header["NAXIS2"] > 0
            if not path.exists():
                path.write_bytes(b)
            print(path.name, hashlib.sha256(b).hexdigest(), len(h))
            return h
        except Exception as exc:
            if i == 3:
                raise
            print(path.name, str(exc)[:140])
            time.sleep(i + 1)


def ns(name, batse=False):
    return (
        NS
        + (
            "batse_lightcurves/" + name + "_batse_psr_hist"
            if batse
            else "lightcurves/" + name
        )
        + ".fits.gz"
    )


def fetch(urls):
    with ThreadPoolExecutor(4) as p:
        return list(p.map(get, urls))


from velocity import BATSE, GBM, delay, window


def vela():
    g, h = fetch([ns("velax1"), SW + "VelaX-1.lc.fits"])
    d = g[2].data
    sw = h[1].data
    k = (sw["DATA_FLAG"] == 0) & (sw["ERROR"] > 0)
    orb = [59114.520845, 8.964214, 0, 113.10451, 0.08715118, 162.33252]
    orb[0] -= orb[1] * (90 - orb[-1]) / 360
    residual = (d["BARYTIME"] - d["PSRTIME"]) * 86400 - delay(d["PSRTIME"], *orb)
    assert max(abs(residual)) < 1.0e-5
    v = np.c_[
        d["PSRTIME"],
        d["FREQUENCY"] * 1e6,
        d["FREQUENCY_ERR"] * 1.0e6,
        d["TSTOP"] - d["TSTART"],
    ]
    return np.c_[sw["TIME"][k] + 0.5, sw["RATE"][k]], v


def sample(g, b, reserve=False):
    d = g[2].data
    d = d[(d["TSTOP"] > 59927) == reserve]
    o = g[1].data[0]
    np.testing.assert_allclose(
        [
            o["BINARYEPOCH"] - 2400000.5,
            o["PBINARY"],
            1e6 * o["PBDOT"],
            o["AXSINI"],
            o["ECCENTRICITY"],
            o["PERIAPSE"],
        ],
        [*GBM, 368.3, 0.462, 310.4],
        rtol=1e-10,
    )
    assert o["EPOCH_TYPE"] == "P"
    ge = d["PSRTIME"]
    offset = (d["BARYTIME"] - ge) * 86400 - delay(ge, *GBM)
    print(
        "Fermi time reconstruction percentiles",
        np.percentile(offset, [0, 25, 50, 75, 100]),
    )
    a = window(
        ge,
        d["FREQUENCY"] * 1.0e6,
        d["TSTOP"] - d["TSTART"],
        d["FREQUENCY_ERR"] * 1.0e6,
        GBM,
        1,
    )
    k = (
        (d["DETECTED"] == 1)
        & (a[:, 1] > 0)
        & (a[:, 2] > 0)
        & np.isfinite(a).all(axis=1)
    )
    f = np.c_[a, d["AMPLITUDE"], d["AMPSIG"], offset, d["TSTOP"], d["TSTART"]][k]
    print("Fermi detections and used", len(d), len(f))
    if reserve:
        return f
    o = b[1].data[0]
    np.testing.assert_allclose(
        [
            o["EPOCH"] - 2400000.5,
            o["PORB"],
            1e6 * o["PORB_DOT"],
            o["AXSINI"],
            o["E"],
            o["OMEGA"],
        ],
        [*BATSE, 368.3, 0.462, 310.4],
        rtol=1e-10,
    )
    assert o["EPOCH_TYPE"] == "Periastron"
    d = b[2].data
    t = d["MEANTIME"] + 40000
    a = window(
        t,
        d["FREQ"] * 1.0e6,
        d["END_TIME"] - d["ST_TIME"],
        d["FREQERR"] * 1.0e6,
        BATSE,
        0,
    )
    k = (
        (d["DETECTED"] == "Y")
        & (a[:, 1] > 0)
        & (a[:, 2] > 0)
        & np.isfinite(a).all(axis=1)
    )
    c = np.c_[
        a,
        d["P_FLUX"],
        d["FLUX_ERR"],
        0 * t,
        d["END_TIME"] + 40000,
        d["ST_TIME"] + 40000,
    ][k]
    print(
        "BATSE total, detected and used", len(d), np.sum(d["DETECTED"] == "Y"), len(c)
    )
    return np.vstack([c, f])


def swift():
    h = get(SW + "GX301-2.lc.fits")
    assert h[1].header["OBJECT"] == "GX 301-2"
    d = h[1].data
    q = (d["DATA_FLAG"] == 0) & (d["ERROR"] > 0) & np.isfinite(d["RATE"])
    print("Swift daily total and selected", len(d), q.sum())
    return np.c_[d["TIME"][q] + 0.5, d["RATE"][q], d["ERROR"][q]]


def archive():
    g, b = fetch([ns("gx301m2"), ns("gx301m2", True)])
    assert g[2].header["OBJECT"] == "GX 301-2"
    assert len(b[1].data) == len(g[1].data) == 1
    np.testing.assert_allclose(
        list(b[1].data[0][:2]), [186.6567, -62.7703], atol=0.0001
    )
    x = sample(g, b)
    r = sample(g, b, True)
    days, v = vela()
    return dict(early=x, late=r, swift=swift(), eclipse=days, control=v)


if __name__ == "__main__":
    import argparse

    opt = argparse.ArgumentParser()
    opt.add_argument(
        "--snapshot",
        action="store_true",
        help="save a new snapshot in the ignored cache",
    )
    args = opt.parse_args()
    items = archive()
    if args.snapshot:
        np.savez_compressed(C / "series.npz", **items)
    else:
        with np.load(HERE / "series.npz") as ref:
            for key, data in items.items():
                prev = ref[key]
                print(key, "prefix", len(prev), "live", len(data))
                np.testing.assert_allclose(data[: len(prev)], prev, rtol=0, atol=1e-8)
