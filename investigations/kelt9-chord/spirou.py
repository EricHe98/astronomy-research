"""Rebuild SPIRou projections and the independent carbon-line cutouts from public spectra.
Run only for an archive replay. The offline verifier reads shadow.npz.
"""

import argparse
import hashlib
import tarfile
import warnings
from datetime import date
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import signal

from shadow import C_LIGHT as c
from shadow import path, rotation, summary

C = Path("../../data/cache/k9")
GRID = "https://archive.stsci.edu/hlsps/bosz/bosz2024/"
SOURCES = {
    "lavail.tar.gz": (
        "https://zenodo.org/api/records/21806418/files/kelt9-zenodo.tar.gz/content",
        "e48c752c8d0ee89e15d16d7d6b28e025ca9b66330bdcaba2f3c2c7732fca7b32",
    ),
    "grid53": (
        GRID + "wavelength_grids/bosz2024_wave_r50000.txt",
        "6ac04a1adcc62ea3578d3ce78e1a05170f838282491c39ee030132ec431745fe",
    ),
}
for temp, digest in (
    (9500, "ef9b248233e39b9405832c42676296fe8666c337228e1ade865bb55af0e28215"),
    (10000, "a860ef40a5ed456775b08369d003d97f51ac0f5d99f1ae8cbd28311a881e75b5"),
):
    name = f"bosz2024_ap_t{temp}_g+4.0_m+0.00_a+0.00_c+0.00_v0_r50000_resam.txt.gz"
    SOURCES[name] = (GRID + "r50000/m+0.00/" + name, digest)


def checked(p, digest):
    with p.open("rb") as fh:
        assert hashlib.file_digest(fh, "sha256").hexdigest() == digest, p


def sources():
    import requests

    C.mkdir(exist_ok=True, parents=True)
    for name, (url, sha) in SOURCES.items():
        p = C / name
        if not p.exists():
            tmp = p.with_suffix(".part")
            with (
                requests.get(url, timeout=(30, 180), stream=True) as r,
                tmp.open("wb") as out,
            ):
                r.raise_for_status()
                for chunk in r.iter_content(2**20):
                    out.write(chunk)
            checked(tmp, sha)
            tmp.replace(p)
        else:
            checked(p, sha)


def spectrum(temp=10000):
    w = np.loadtxt(C / "grid53") / 10
    (name,) = [n for n in SOURCES if n.startswith(f"bosz2024_ap_t{temp}_")]
    f, b = np.loadtxt(C / name).T[:2]
    k = (w > 940) & (w < 2500.0)
    return w[k], 1 - f[k] / b[k]


def check_frame(mjd, btjd, berv, waves):
    """Separate check on time standard and sign of the wavelength correction."""
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    star = SkyCoord("20h31m26.43s +39d56m20.3s")
    cfht = EarthLocation.from_geodetic(-155.4681, 19.825, 4204)
    t = Time(mjd, format="mjd", scale="utc", location=cfht)
    velocity = star.radial_velocity_correction(obstime=t).to_value("km/s")
    times = (t.tdb + t.light_travel_time(star)).jd - 2457000
    dt = max(abs(times - btjd)) * 86400
    diff = max(abs(velocity - berv))
    grid = 299792.458 * np.nanmedian(np.log(waves[:, 7] / waves[0, 7]), axis=1)
    slope = np.polyfit(velocity, grid, 1)[0]
    print(
        "Max clock (s), velocity (km/s) differences and order shift slope",
        dt,
        diff,
        slope,
    )
    assert dt < 0.005 and diff < 0.002 and abs(slope - 1) < 0.01


def read(files):
    mjd = []
    t = []
    f = []
    e = []
    ws = []
    berv = []
    for x in files:
        with fits.open(x) as h:
            q = h[3].header
            assert q["CORRBERV"] and h[3].name == "StokesI"
            mjd.append(q["MJDFWCEN"])
            t.append(q["BJDFWCEN"] - 2457000)
            f.append(np.array(h[3].data, float))
            e.append(np.array(h[4].data, float))
            ws.append(np.array(h[7].data, float))
            berv.append(q["MEANBERV"])
    t, f, e, ws, berv = map(np.array, (t, f, e, ws, berv))
    check_frame(mjd, t, berv, ws)
    return (
        (t - 1162.09128 + 0.74055958) % 1.48111916 * 24 - 0.74055958 * 24,
        f,
        e,
        ws,
        berv,
        t,
    )


def air2vac(w):
    z = (1000 / w) ** 2
    return w * (1 + 1.0e-8 * (8342.13 + 2406030 / (130 - z) + 15997 / (38.9 - z)))


def lines(temp=10000, cut=0.02):
    w, y = spectrum(temp)
    w = air2vac(w)
    ids = signal.find_peaks(y, distance=4, prominence=cut)[0]
    bad = [1083, 1083.3, 2206.24, 2208.97]
    for m in [3, 4, 5]:
        for n in range(m + 1, 65):
            bad.append(1e9 / 10967758.34 / (m**-2 - n**-2))
    hood = np.min(abs(np.log(w[ids, None] / np.array(bad))), 1) * c
    ok = (hood > 1100) & (w[ids] > 975) & (w[ids] < 2420)
    ids = ids[ok]
    return w[ids], y[ids]


def stacks(t, f, e, w, temp=10000, cut=0.02):
    # extract all metal lines with usable adjacent continuum and stable pixels
    lam, dep = lines(temp, cut)
    V = np.arange(-330.0, 331.0, 2.0)
    W = np.nanmedian(w, axis=0)
    rows = []
    for x, y in zip(lam, dep):
        for j, a in enumerate(W):
            if (
                not np.isfinite(a).any()
                or np.nanmax(a) < x * 1.0009
                or np.nanmin(a) > x * 0.9991
            ):
                continue
            ind = np.where(abs((a / x - 1) * c) < 380)[0]
            if len(ind) < 2:
                continue
            u = (w[:, j, ind] / x - 1) * c
            if not np.isfinite(u).all() or not (np.diff(u, axis=1) > 0).all():
                continue
            h = np.array([np.searchsorted(v, V) for v in u]).clip(1, len(ind) - 1)
            lo = np.take_along_axis(u, h - 1, axis=1)
            hi = np.take_along_axis(u, h, axis=1)
            r = (V - lo) / (hi - lo)

            def sample(Z, j=j, ind=ind, r=r, h=h):
                a = Z[:, j, ind]
                return np.where(
                    (r < 0) | (r > 1),
                    np.nan,
                    np.take_along_axis(a, h - 1, axis=1) * (1 - r)
                    + np.take_along_axis(a, h, axis=1) * r,
                )

            F = sample(f)
            E = sample(e)
            sn = F / E
            clip = (sn > 65) & (F > 0.6) & (F < 1.4)
            good = (clip.all(axis=0)) & (
                np.nanstd(F, axis=0) < 2 * np.nanmedian(E, axis=0)
            )
            if (
                sum(good) < 180
                or sum(good & (abs(V) < 115)) < 75
                or sum(good & (abs(V) > 165)) < 80
            ):
                continue
            wt = np.nanmedian(sn[:, good]) ** 2
            rows.append((x, y, j, wt, F[:, good], good))
    # highest S/N order per line
    rows = sorted(
        {r[0]: r for r in sorted(rows, key=lambda z: z[3])}.values(), key=lambda z: z[0]
    )
    Y = np.zeros((len(rows), len(t), len(V)))
    A = np.zeros((len(rows), len(V)))
    for k, (x, y, j, wt, F, good) in enumerate(rows):
        # residual fractional flux in common barycentric frame. Subtract line area's local affine continuum
        v = V[good]
        side = abs(v + 18) > 150
        S = np.stack([np.ones_like(v), v], axis=1)
        N = F / np.mean(F, axis=0) - 1
        N -= np.linalg.lstsq(S[side], N[:, side].T, rcond=None)[0].T @ S.T
        Y[k][:, good] = N
        A[k, good] = y * wt
    return V, Y, A, np.array([r[:4] for r in rows])


def templates(temp):
    # BOSZ surface line profile. include known stellar line blends, exclude hydrogen from discovery mask only.
    w, p = spectrum(temp)
    x = c * np.log(air2vac(w))
    xx = np.arange(np.ceil(x.min()), np.floor(x.max()))
    depth = np.interp(xx, x, p)
    return (
        xx,
        signal.fftconvolve(depth, rotation(np.arange(-115, 116)), "same"),
        signal.fftconvolve(depth, rotation(np.arange(-9, 10), 9.3, 0.0), "same"),
    )


def experiment(t, V, A, L, yr, temp=9500, dop=-18):
    # predicted fractional boost for each of 3 trajectories, profile relative to nearby stellar continuum
    xx, dc, star = templates(temp)
    z = c * np.log(L[:, 0, None]) + c * np.log1p(V / c)[None, :] - dop
    dc = np.interp(z, xx, dc)
    allm = []
    for d in [1, 0, -1]:
        v, g = path(t, yr, d)
        m = (
            0.0064
            * g[None, :, None]
            * (np.interp(z[:, None, :] - v[None, :, None], xx, star) - dc[:, None])
            / (1 - dc[:, None])
        )
        m -= m.mean(axis=1, keepdims=True)
        for k in range(len(L)):
            a = abs(V + 18) > 150
            good = (A[k] > 0) & a
            m[k] -= np.polyval(np.polyfit(V[good], m[k][:, good].T, 1)[:, :, None], V)
        allm.append(m)
    return np.array(allm)


def mini(t, V, Y, A, L, yr):
    M = experiment(t, V, A, L, yr)

    def stack(mask):
        r = A[mask]
        w = r.sum(axis=0)
        assert w.min() > 0

        def mean(x):
            return (r[:, None, :] * x[mask]).sum(0) / w

        return np.stack([mean(j) for j in [Y, *M]])

    full = stack(L[:, 0] > 0)
    skip = stack(L[:, 2] != 7)
    # Only the fixed-track amplitudes of the three synthetic signals enter calibration.
    injection = np.array([summary(a, t, V, yr)[:, 195] for a in full[1:]])
    return {
        "t": t,
        "V": V,
        "yr": yr,
        "profiles": full[0].astype("f4"),
        "skip7": skip[0].astype("f4"),
        "L": L,
        "injection": injection,
    }


def unpack():
    source = C / "lavail.tar.gz"
    files = {k: [] for k in ["2025-09-07", "2026-07-03", "2026-07-06"]}
    with tarfile.open(source, mode="r|gz") as archive:
        for m in archive:
            path = Path(m.name)
            if not (
                m.isfile()
                and len(path.parts) == 3
                and path.parts[0] == "spirou"
                and path.name.endswith("p.fits")
                and path.parts[1] in files
            ):
                continue
            assert path.name[:-6].isdigit() and not (C / path.name).is_symlink()
            q = C / path.name
            block = archive.extractfile(m).read()
            if q.exists():
                assert q.read_bytes() == block, q
            else:
                q.write_bytes(block)
            assert q.stat().st_size == m.size
            files[path.parts[1]].append(q)
    return files


def rebuild():
    sources()
    packet = {}
    for (day, p), n in zip(unpack().items(), [33, 32, 33], strict=True):
        assert len(p) == len(set(p)) == n
        yr = (date.fromisoformat(day) - date(2019, 6, 15)).days / 365.25
        p = sorted(p)
        t, f, e, w, berv, bjd = read(p)
        assert np.all(np.diff(t) > 0)
        from astropy.time import Time

        assert np.all(np.abs(bjd + 2457000 - Time(day).jd) < 1)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="All-NaN slice encountered")
            V, Y, A, L = stacks(t, f, e, w)
        data = mini(t, V, Y, A, L, yr)
        wave = w[:, 7].mean(axis=0)
        wave = wave[(wave > 1067.96) & (wave < 1071.595)]
        flux = np.stack([np.interp(wave, x, y) for x, y in zip(w[:, 7], f[:, 7])])
        assert np.isfinite(flux).all()
        data.update(
            ids=np.array([int(a.name[:-6]) for a in p]),
            btjd=bjd,
            berv=berv,
            w=wave,
            f=flux.astype("f4"),
        )
        packet.update({day + "_" + k: v for k, v in data.items()})
        print(day, n, "sequences", len(L), "usable lines")
    return packet


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace shadow.npz instead of checking it"
    )
    args = parser.parse_args()
    data = rebuild()
    if args.write:
        np.savez_compressed("shadow.npz", **data)
    else:
        with np.load("shadow.npz") as ref:
            assert set(data) == set(ref)
            for key, val in data.items():
                np.testing.assert_allclose(
                    val,
                    ref[key],
                    rtol=1e-7,
                    atol=1e-9 if not key.endswith("injection") else 1.0e-4,
                    err_msg=key,
                )
        print("Packet reproduced")
