"""Public TESS light curves and independent local apertures."""

import io, zipfile
from concurrent.futures import ThreadPoolExecutor
import requests
import numpy as np
from astropy.io import fits
from obtain import CACHE, get
from model import PAPER

SECTORS = (14, 26, 40, 41, 53, 54, 80, 81)
SPOC = {
    14: "tess2019198215352-s0014-0000000120571842-0150-s",
    80: "tess2024170053053-s0080-0000000120571842-0275-s",
    81: "tess2024196212429-s0081-0000000120571842-0276-s",
}
QLP = "hlsp_qlp_tess_ffi_s{0:04d}-0000000120571842_tess_v01_llc.fits"
TESSCUT = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def survey(s):
    if s == 26:
        return
    if s in SPOC:
        n = SPOC[s] + "_lc.fits"
        u = (
            f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04}/0000/0001/2057/1842/"
            + n
        )
        get(u, n)
    n = QLP.format(s)
    u = (
        f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{s:04}/0000/0001/2057/1842/"
        + n
    )
    get(u, n)


def ffi(s):
    p = CACHE / f"s{s}.fits"
    if p.exists():
        return
    params = dict(ra=285.57399, dec=38.400819, x=11, y=11, units="px", sector=s)
    r = requests.get(TESSCUT, params=params, timeout=200)
    r.raise_for_status()
    z = zipfile.ZipFile(io.BytesIO(r.content))
    (n,) = [n for n in z.namelist() if n.endswith(".fits")]
    data = z.read(n)
    with fits.open(io.BytesIO(data)) as h:
        assert len(h[1].data) > 300
    p.write_bytes(data)


def fetch():
    def run(job):
        f, s = job
        try:
            f(s)
            print(f.__name__, s, "ok", flush=True)
        except Exception as e:
            raise RuntimeError(f"Failed {f.__name__} for sector {s}") from e

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(run, [(f, s) for f in (survey, ffi) for s in SECTORS]))


from astropy.wcs import WCS
import warnings


def read(s, alt=False):
    if s == 26:
        with fits.open(CACHE / "s26.fits") as h:
            assert h[1].header["1CRV4P"] > 2092
            return
    if alt:
        name = f"s{s}.fits"
    elif s in SPOC:
        name = SPOC[s] + "_lc.fits"
    else:
        name = QLP.format(s)
    with fits.open(CACHE / name) as h:
        assert h[0].header["SECTOR"] == s and h[1].header["BJDREFI"] == 2457000
        d = h[1].data
        t = np.array(d["TIME"], float) + 7000
        dt = float(h[1].header["TIMEDEL"]) * 24
        valid = (d["QUALITY"] == 0) & np.isfinite(t)
        blank = np.ones(len(t), bool)
        for t0 in PAPER[PAPER[:, 1] > 80, 2]:
            blank &= abs(t - t0) * 24 > 5
        if alt:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                x, y = WCS(h[2].header).all_world2pix([[285.57399, 38.400819]], 0)[0]
            b, a = np.indices((11, 11))
            r = np.hypot(a - x, b - y)
            f = d["FLUX"].astype(float)
            w = np.exp(-(r**2) / (2 * 0.68**2)) * (r < 1.4)
            target = f[:, w > 0] @ w[w > 0]
            # Unweighted comparison pixels outside the target, fitted on masked cadences.
            bg = f[:, r > 2.5]
            valid &= np.isfinite(target) & np.isfinite(bg).all(axis=1)
            keep = valid & blank
            X = bg - np.median(bg[keep], axis=0)
            scale = np.median(abs(X[keep]), axis=0)
            X /= np.maximum(scale, 0.01)
            _, _, V = np.linalg.svd(X[keep], full_matrices=False)
            A = np.column_stack((np.ones(len(t)), X @ V[:6].T))
            for _ in range(3):
                b = np.linalg.lstsq(A[keep], target[keep], rcond=None)[0]
                raw = target - A @ b
                keep = valid & blank & (abs(raw) < 6 * np.median(abs(raw[keep])))
            # Fixed normalization only. Each visit has its own fitted depth.
            y = raw * 1000 / np.median(target[keep])
        else:
            assert h[0].header["TICID"] == 120571842
            y = d["PDCSAP_FLUX" if s in SPOC else "KSPSAP_FLUX"].astype(float)
            valid &= np.isfinite(y)
            y = (y / np.median(y[valid & blank]) - 1) * 1000
        return t[valid], y[valid], dt, blank[valid]


def eligible(x, dt, d):
    return all(
        (abs(x - side * d / 2) < 1).sum() * dt >= 0.999
        and ((x * side > 3.5) & (x * side < 9)).sum() * dt >= 0.999
        for side in (-1, 1)
    )


def ledger(alt=False):
    for s in SECTORS:
        data = read(s, alt)
        if data is None:
            continue
        t, y, dt, blank = data
        for j, e, t0, err, b, d in PAPER[PAPER[:, 1] > 80]:
            if min(t) - 0.4 < t0 < max(t) + 0.4:
                x = 24 * (t - t0)
                m = abs(x) < 9
                print(
                    s,
                    "bc"[int(j)],
                    int(e),
                    eligible(x, dt, d),
                    m.sum(),
                    round(dt * 60, 2),
                    np.round(
                        [((abs(x - k * d / 2) < 1).sum() * dt / 2) for k in [-1, 0, 1]],
                        3,
                    ),
                    round(np.median(abs(np.diff(y[blank]))) * np.sqrt(dt) / 0.954, 2),
                )


def collect():
    from test_duration import controls

    scores = {}
    rows = []
    for s in SECTORS:
        for alt in [False, True]:
            data = read(s, alt)
            if data is None:
                continue
            t, y, dt, blank = data
            for j, e, t0, err, b, d in PAPER[PAPER[:, 1] > 80]:
                x = 24 * (t - t0)
                if not (min(t) - 0.4 < t0 < max(t) + 0.4):
                    continue
                use = eligible(x, dt, d)
                w = np.median(abs(np.diff(y[blank]))) / 0.954
                if use and not alt:
                    score, w, pool = controls(t, y, dt, blank, int(e), d)
                    scores[str(int(e))] = score
                    scores["sigma" + str(int(e))] = w
                    scores["pool" + str(int(e))] = pool
                m = abs(x) < 9
                rows.extend(
                    [int(e), s, int(alt), use, dt, w, xx, yy]
                    for xx, yy in zip(x[m], y[m])
                )
    np.savez_compressed("calibration.npz", **scores)
    return np.array(rows, dtype=float)


if __name__ == "__main__":
    fetch()
    ledger()
