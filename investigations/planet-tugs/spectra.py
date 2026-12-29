"""Public 1D spectra from ESO. One immutable product ID per exposure."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from orbit import ROOT

C = ROOT.parents[1] / "data/cache/planet-tugs/harps"
QUERY = """select t_min,t_exptime,dp_id,proposal_id,instrument_name,target_name from ivoa.ObsCore where 1=intersects(s_region,circle('ICRS',326.34174,-12.78335,0.015)) and instrument_name='HARPS' and dataproduct_type='spectrum' order by t_min"""


def fetch(file, url, params=None):
    C.mkdir(exist_ok=True, parents=True)
    p = C / file
    if not p.exists():
        for j in range(5):
            try:
                r = requests.get(url, params=params, timeout=(25, 180))
                r.raise_for_status()
                if not r.content.startswith((b"SIMPLE", b"t_min,")):
                    raise ValueError(str(r.content[:70]))
                p.write_bytes(r.content)
                break
            except (ValueError, OSError) as e:
                print(file, j, type(e).__name__, flush=True)
                if j == 4:
                    raise
                time.sleep(5 * (1 + j))
    return p


def roster():
    p = fetch(
        "eso.csv",
        "https://archive.eso.org/tap_obs/sync",
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=QUERY),
    )
    d = pd.read_csv(p)
    d = d[d.t_min < 59865].sort_values(["t_min", "dp_id"])
    assert len(d) == 154 and d.dp_id.is_unique
    return d


def product(r):
    p = fetch(
        r.dp_id.replace(":", "-") + ".fits",
        "https://dataportal.eso.org/dataPortal/file/" + r.dp_id,
    )
    with fits.open(p, memmap=False) as h:
        a = h[0].header
        assert abs(a["RA"] - 326.34174) < 0.015 and abs(a["DEC"] + 12.78335) < 0.015
        assert abs(r.t_min - a["MJD-OBS"]) < 0.0001
        f = h[1].data[0]
        wave = np.asarray(f["WAVE"], float)
        flux = np.asarray(f["FLUX"], float)
        assert np.all(np.diff(wave) > 0)
        return a, wave, flux, sha256(p.read_bytes()).hexdigest()


# Small-shift differential spectrometry. Train the template only through 2019.
CHUNKS = np.r_[
    np.arange(4380, 4780, 50), np.arange(4930, 5230, 50), np.arange(5360, 5810, 50)
]
GRID = CHUNKS[:, None] + np.arange(1250) * 0.04
C_MS = 299792458.0


def prepare(r):
    from scipy.ndimage import gaussian_filter1d

    a, w, f, digest = product(r)
    assert a["SPECSYS"] == "BARYCENT" and a["SPEC_RES"] == 115000
    # Smooth before resampling. 0.024 A is much narrower than the rotating photosphere.
    j = (w > 4370) & (w < 5820)
    z = np.interp(GRID, w[j], gaussian_filter1d(f[j], 2.4))
    z /= np.nanmedian(z, axis=1)[:, None]
    meta = [
        r.dp_id,
        r.proposal_id,
        r.t_min + r.t_exptime / 172800.0,
        r.t_exptime,
        a["SNR"],
        a["ESO DRS BERV"],
        digest,
    ]
    return meta, z


def shifts(data, ref):
    from scipy.ndimage import gaussian_filter1d
    from orbit import remove

    out = []
    for wave, t, block in zip(GRID, ref, data.transpose(1, 0, 2)):
        # Linear continuum, slope, relative line strength and Doppler derivative.
        h = gaussian_filter1d(t, 1.6)
        v = -wave * np.gradient(h, wave, edge_order=2) / C_MS
        j = (
            np.isfinite(t + h + v)
            & (abs(t - 1) < 0.65)
            & (wave > wave.min() + 1)
            & (wave < wave.max() - 1)
        )
        x = np.column_stack((np.ones_like(t), wave - wave.mean(), h - 1))[j]
        a = remove(x, v[j])
        # A fixed template derivative measures all seasons on a common scale.
        y = gaussian_filter1d(block, 1.6, axis=1)[:, j].T
        ok = np.all(np.isfinite(y), axis=0)
        if ok.sum() < 0.9 * len(data):
            raise ValueError("nonfinite spectral segment")
        r = remove(x, y[:, ok] - h[j, None])
        # Bound isolated cosmic rays at 5% of continuum, well beyond a 0.2 km/s shift.
        dv = np.full(len(data), np.nan)
        dv[ok] = (a @ np.clip(r, -0.05, 0.05)) / (a @ a)
        out.append(dv)
    return np.array(out).T


def daylight(times):
    from astropy.time import Time
    from astropy.coordinates import EarthLocation, get_sun, AltAz
    from astropy.utils import iers

    iers.conf.auto_download = False
    t = Time(np.asarray(times), format="mjd")
    return (
        get_sun(t)
        .transform_to(
            AltAz(
                obstime=t,
                location=EarthLocation.from_geodetic(-70.7346, -29.2584, 2400),
            )
        )
        .alt.deg
    )


def velocities():
    d = roster()
    with ThreadPoolExecutor(4) as pool:
        meta, F = zip(*pool.map(prepare, d.itertuples()))
    ledger = pd.DataFrame(
        meta, columns=["product", "program", "mjd", "seconds", "snr", "berv", "sha256"]
    )
    ledger["sun_alt"] = daylight(ledger.mjd)
    F = np.array(F)
    template = np.nanmedian(F[ledger.mjd < 58849], axis=0)
    dv = shifts(F, template)
    # Shift real noisy spectra with interpolation, independent of the local derivative.
    moved = np.array(
        [[np.interp(w / (1 + 200.0 / C_MS), w, g) for w, g in zip(GRID, f)] for f in F]
    )
    gain = shifts(moved, template) - dv
    ledger["injected_ms"] = np.nanmedian(gain, axis=1)
    for a, v in zip(CHUNKS, dv.T):
        ledger[f"v{a}"] = v
    return ledger


if __name__ == "__main__":
    out = velocities()
    print(out[["snr", "injected_ms"]].describe())
    out.to_csv(
        ROOT / "harps.csv", index=False, float_format="%.9f", lineterminator="\n"
    )
