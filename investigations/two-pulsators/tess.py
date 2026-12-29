"""A second-spacecraft test of the signed Kepler light times (a4e5224)."""
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from motion import ellipse
from obtain import C
from pulses import modes

# KIC: TIC, TESS-SPOC, QLP, TESSCut recovery including unusable footprints.
SETS = {
    9598448: (271880730, (14, 15, 40, 41, 54), (81, 82), (55, 74, 75)),
    4471379: (138215118, (), (40, 41, 54, 55, 81, 82), (14, 75)),
}
PAIRS = (14, 40, 54, 74, 81)
SOURCE = Path(__file__).with_name("tess.npz")


def file(k, s, kind):
    import io
    from zipfile import ZipFile
    import requests

    tic = SETS[k][0]
    cut = kind == "cut"
    path = C / f"review-{kind}-{k if cut else tic}-{s}.fits"
    if path.exists():
        return path
    C.mkdir(parents=True, exist_ok=True)
    if cut:
        r = pd.read_csv("orbits.csv").set_index("KIC").loc[k]
        response = requests.get("https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                                params=dict(ra=r.ra, dec=r.dec, sector=s, x=7, y=7, units="px"),
                                timeout=(20, 160))
        response.raise_for_status()
        with ZipFile(io.BytesIO(response.content)) as z:
            name, = [n for n in z.namelist() if n.endswith(".fits")]
            raw = z.read(name)
    else:
        stem = f"{tic:016d}"
        group = "/".join(stem[i:i+4] for i in range(0, 16, 4))
        if kind == "T":
            uri = (f"mast:HLSP/tess-spoc/s{s:04d}/target/{group}/"
                   f"hlsp_tess-spoc_tess_phot_{stem}-s{s:04d}_tess_v1_lc.fits")
        else:
            uri = (f"mast:HLSP/qlp/s{s:04d}/{group}/"
                   f"hlsp_qlp_tess_ffi_s{s:04d}-{stem}_tess_v01_llc.fits")
        response = requests.get("https://mast.stsci.edu/api/v0.1/Download/file/",
                                params={"uri": uri}, timeout=(20, 90))
        response.raise_for_status()
        raw = response.content
    if not raw.startswith(b"SIMPLE"):
        raise ValueError(f"Bad TESS product for {k}, sector {s}")
    path.write_bytes(raw)
    return path


def extract(r, s, kind):
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(file(r.KIC, s, kind)) as h:
        hdr, a = h[1].header, h[1].data
        assert hdr["TIMESYS"] == "TDB" and hdr["BJDREFI"] == 2457000
        assert h[0].header["SECTOR"] == s
        t, quality = a["TIME"].astype(float), a["QUALITY"]
        ok = (quality == 0) & np.isfinite(t)
        if kind == "cut":
            x, y = WCS(h[2].header).world_to_pixel_values(r.ra, r.dec)
            assert max(abs(x-3), abs(y-3)) < 1.1
            j, i = np.indices((7, 7))
            radial = np.hypot(i-x, j-y)
            cube = a["FLUX"].astype(float)
            ok &= np.isfinite(cube).all(axis=(1, 2))
            aperture = radial < 1.65
            flux = cube[ok][:, aperture].sum(1) - aperture.sum()*np.median(
                cube[ok][:, radial > 2.6], axis=1)
            dt = np.median(np.diff(t[ok]))
            arrays = [t, quality, cube]
        else:
            assert h[0].header["TICID"] == SETS[r.KIC][0]
            name = next(n for n in ["PDCSAP_FLUX", "DET_FLUX", "KSPSAP_FLUX"] if n in a.names)
            y = a[name].astype(float)
            ok &= np.isfinite(y) & (y > 0)
            flux, dt = y[ok], hdr["TIMEDEL"]
            arrays = [t, quality, y]
        digest = sha256()
        for v in arrays:
            z = v.astype("<f8", copy=True)
            z[np.isnan(z)] = np.nan
            digest.update(z.tobytes())
        level = np.median(flux)
        if kind == "cut" and level < 50:
            # No measurable central star on the two masked edge footprints.
            return np.empty((2, 0), dtype=np.int32), [len(t), ok.sum(), dt, level, 0], digest.hexdigest()
        ticks = np.rint(t[ok]*86400000).astype(np.int64)
        signal = np.rint(1e8*(flux/level-1))
        assert np.max(abs(signal)) < 2**31
        return (np.vstack((np.diff(ticks, prepend=ticks[0]), signal)).astype("<i4"),
                [len(t), ok.sum(), dt, level, ticks[0]], digest.hexdigest())


def archive():
    payload = {}
    for r in pd.read_csv("orbits.csv").itertuples():
        if r.KIC not in SETS:
            continue
        for kind, sectors in zip(("T", "Q", "cut"), SETS[r.KIC][1:], strict=True):
            for s in sectors:
                name = f"{r.KIC}_{s}"
                a, info, fingerprint = extract(r, s, kind)
                payload[name] = a
                payload[name+"_meta"] = np.array(info)
                payload[name+"_digest"] = np.array(fingerprint)
    return payload


def clocks(r, packet):
    t, f, sign, scatter, _, high = modes(r, packet)
    c = np.where(high, packet[f"{r.KIC}alias"], packet[f"{r.KIC}coef"])
    x = np.c_[np.ones(len(t)), (t-5500)/365.25, ellipse(t, r)[1]]
    slope = np.linalg.lstsq(x, np.unwrap(np.angle(c), axis=0), rcond=None)[0][1]
    return f + slope/(2*np.pi*365.25), sign, scatter < .15


def fit(t, flux, f, dt):
    angle = 2*np.pi*(t[:, None]-5500)*f
    wave = np.c_[np.cos(angle), np.sin(angle)]*np.tile(np.sinc(dt*f), 2)
    bins = np.floor((t-t.min())/1.)
    z = np.c_[wave, flux]
    for block in np.unique(bins):
        m = bins == block
        q = np.linalg.qr(np.vander(t[m]-t[m].mean(), 3))[0]
        z[m] -= q @ (q.T @ z[m])
    beta, _, rank, _ = np.linalg.lstsq(z[:, :-1], z[:, -1], rcond=None)
    assert rank == 2*len(f)
    return beta[:len(f)] - 1j*beta[len(f):]


def score(r, f, sign, time, values, drift=False):
    neg, pos = (r.a1, r.a2) if r.KIC == 9598448 else (r.a2, r.a1)
    axis = np.where(sign<0, -neg, pos)
    angle = -2*np.pi * ellipse(time, r)[1][:,None]*f/86400
    unit = values/np.abs(values)
    spans = np.linspace(-.5,.5,1001) if drift else np.array([0.])
    slope = np.exp(2j*np.pi*np.outer(spans, (time-time.mean())/1826.25))
    costs = []
    for choice in (axis, 0., np.where(sign<0,pos,-neg), -neg, pos):
        corrected = unit*np.exp(-1j*angle*choice)
        costs.append(1-np.abs(slope@corrected).max(axis=0)/len(time))
    return np.array(costs)


def read(r, packet, kepler, extra):
    f, sign, keep = clocks(r, kepler)
    rows, values = [], []
    for kind, sectors in zip(("T","Q","cut"), SETS[r.KIC][1:], strict=True):
        if kind == "cut" and not extra:
            continue
        for s in sectors:
            name = f"{r.KIC}_{s}"
            total, valid, dt, level, first = packet[name + "_meta"]
            ticks, scaled = packet[name]
            if not len(ticks):
                assert kind == "cut" and level < 50
                continue
            assert len(ticks) == valid and valid <= total and np.all(ticks[1:] > 0)
            t = (first + np.cumsum(ticks)) / 86400000 + 7000
            rows.append([s, t.mean()])
            values.append(fit(t, scaled/1e8, f, dt)[keep])
    sector, t = np.array(rows).T
    return sector, t, f[keep], sign[keep], np.array(values)


def free_axes(r, t, f, sign, values):
    # Signed light-seconds. Each mode retains its own constant phase.
    grid = np.arange(-3000,3001,2)
    arg = (2j*np.pi/86400)*np.outer(ellipse(t,r)[1],f)
    phasor = values / np.abs(values)
    prof = 1 - np.abs((phasor*np.exp(arg[None,:,:]*grid[:,None,None])).mean(axis=1))
    out = []
    for mask in (sign < 0, sign > 0, np.ones(len(f),bool)):
        loss = prof[:,mask].sum(axis=1)
        out.extend((grid[loss.argmin()], loss.min()))
    return np.array(out)


def compare_tess(r, sector, t, f, sign, values):
    cost = score(r, f, sign, t, values)
    shifts = score(r, f, sign, t, values, True)
    free = free_axes(r, t, f, sign, values)
    leave, delete = [], []
    for n in PAIRS:
        keep = ~np.isin(sector, (n, n+1))
        if not np.all(keep):
            leave.append(score(r,f,sign,t[keep],values[keep]).sum(axis=1))
            delete.append(free_axes(r,t[keep],f,sign,values[keep]))
    return cost, shifts.sum(axis=1), free, np.array(leave), np.array(delete)


def orbital_stress(r, t, f, sign, values):
    from types import SimpleNamespace
    rng = np.random.default_rng(991 + r.KIC)
    ids = ("P", "e", "w", "tp", "a1", "a2")
    samples = {}
    for key in ids:
        z = rng.normal(size=(2048,1))
        sigma = np.where(z > 0, getattr(r,"E_"+key), getattr(r,"e_"+key))
        samples[key] = getattr(r,key) + sigma*z
    draws = SimpleNamespace(**samples)
    axis = (-draws.a1, draws.a2) if r.KIC == 9598448 else (-draws.a2, draws.a1)
    angle = -2j*np.pi*ellipse(t[None,:],draws)[1][:,:,None]*f/86400
    unit = values/abs(values)
    def cost(x):
        return (1-abs((unit*np.exp(-angle*x[:,None,:])).mean(axis=1))).sum(axis=1)
    two = cost(np.where(sign<0,*axis))
    others = np.minimum(cost(axis[0]), cost(axis[1]))
    return np.sum((two<others)&(two<(1-abs(unit.mean(axis=0))).sum()))


def centered(r, sector, t, f, sign, values):
    neg, pos = (r.a1, r.a2) if r.KIC == 9598448 else (r.a2, r.a1)
    v = ellipse(t, r)[1]
    prediction = np.outer(v - v.mean(),np.where(sign<0,-neg,pos))/60
    unit = values / abs(values)
    obs = -np.angle(unit/unit.mean(axis=0))*1440/(2*np.pi*f)
    obs -= obs.mean(axis=0)
    return prediction, obs


def differential(x, y, sign):
    # Any common light path cancels within a sector, even for a wrong ellipse.
    # Work on the short phase branch, then drop each oscillator in turn.
    tests = []
    for i in range(-1, len(sign)):
        use = np.arange(len(sign)) != i

        def difference(v):
            return (np.median(v[:, use & (sign > 0)], axis=1)
                    - np.median(v[:, use & (sign < 0)], axis=1))

        dx, dy = difference(x), difference(y)
        tests.append([np.sqrt(np.mean((dy-dx)**2)), np.sqrt(np.mean(dy**2))])
    return np.array(tests)


def check(r, kepler):
    with np.load(SOURCE) as packet:
        for extra in (False, True):
            sector, t, f, sign, values = read(r, packet, kepler, extra)
            score0, drift, free, leave, deleted = compare_tess(r, sector, t, f, sign, values)
            passed = orbital_stress(r, t, f, sign, values)
            costs = score0.sum(axis=1)
            x, y = centered(r, sector, t, f, sign, values)
            rms = np.sqrt(np.mean((x-y)**2))
            null = np.sqrt(np.mean(y*y))
            print("TESS", r.KIC, "include cutouts", extra, "sectors", sector.astype(int))
            print("two, zero, reversed, all negative, all positive", costs, "with drift", drift)
            print("free negative, positive and common axes and costs", free)
            print("pair deletions", leave, "free axes", deleted[:,[0,2]])
            print("minutes rms / flat", rms, null, "orbit stress", passed, "/ 2048")
            diff = differential(x, y, sign)
            print("difference rms / flat, then omit each mode (min)", diff)
            assert len(f) == 5 and np.max(np.ptp(y, axis=0)*f/1440) < .5
            if not extra:
                target = [1.452, 23.252] if r.KIC == 9598448 else [6.401, 3.728]
                np.testing.assert_allclose(diff[0], target, atol=.001)
                if r.KIC == 9598448:
                    assert diff[:, 0].max() < 3 and diff[:, 1].min() > 23
                    assert free[5] > 1.74 and free[1]+free[3] < .031
            if r.KIC == 9598448:
                assert len(t) == (9 if extra else 7)
                assert np.all(score0[0] < score0[1])
                assert np.all(leave[:, :1] < leave[:, 1:])
                assert np.argmin(drift) == 0 and passed == 2046
                expected = [0.036,1.734,3.854,1.736,2.154] if extra else [0.039,1.810,3.987,1.830,2.196]
                np.testing.assert_allclose(free[[0,2]], [-890,960] if extra else [-910,954])
                assert rms < 2.23 and null > 11.5
            else:
                assert len(t) == (7 if extra else 6) and np.argmin(costs) == 3
                assert passed == (534 if extra else 0)
                expected = [.357,.448,.784,.333,.809] if extra else [.387,.423,.649,.249,.787]
            np.testing.assert_allclose(costs, expected, atol=.001)


if __name__ == "__main__":
    # Normal offline verification is run through verify.py. This re-extracts
    # public inputs and compares all retained cadences and digests.
    with np.load(SOURCE) as reference:
        rebuilt = archive()
        assert set(reference) == set(rebuilt)
        for k, v in rebuilt.items():
            if k.endswith("_meta"):
                np.testing.assert_allclose(reference[k], v, rtol=1e-10, atol=1e-10)
            else:
                np.testing.assert_array_equal(reference[k], v)
    print("Verified TESS science digests and reduced time series.")
