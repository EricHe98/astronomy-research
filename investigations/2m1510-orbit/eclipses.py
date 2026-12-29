"""Public TESS eclipse test. Only --archive requires FITS and network support."""
import hashlib
import io
from pathlib import Path
from functools import lru_cache
import zipfile

import numpy as np
from orbit import PE, T0

CACHE = Path("../../data/cache/2m1510")
SECTORS = (11, 38, 65, 91)
CYCLES = (31, 66, 101, 102, 135)
TGLC = "mast:HLSP/tglc/s0011/cam1-ccd3/0062/1259/5980/9287/hlsp_tglc_tess_ffi_gaiaid-6212595980928732032-s0011-cam1-ccd3_tess_v1_llc.fits"


def download(sec):
    import requests

    p = CACHE / (f"sector-{sec}.fits" if sec else "tglc11.fits")
    if not p.exists():
        if sec:
            r = requests.get("https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                             params = dict(ra=227.6988, dec=-28.3051, sector=sec, x=11, y=11, units="px"), timeout=180)
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                f, = [k for k in z.namelist() if k.endswith(".fits")]
                raw = z.read(f)
        else:
            r = requests.get("https://mast.stsci.edu/api/v0.1/Download/file",
                             params = dict(uri=TGLC), timeout=90)
            r.raise_for_status()
            raw = r.content
        assert raw.startswith(b"SIMPLE  ")
        p.write_bytes(raw)
    return p


def extract(sec):
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time

    with fits.open(download(sec)) as h:
        assert h[0].header["SECTOR"] == sec and h[1].header["TIMEPIXR"] == .5
        hdr = h[1].header
        fr = hdr["NUM_FRM"]
        assert fr == {11: 900, 38: 300, 65: 100, 91: 100}[sec]
        assert abs(fr * 2 - hdr["TIMEDEL"] * 86400) < 1e-5
        assert hdr["TIMESYS"] == "TDB" and hdr["BJDREFI"] == 2457000
        assert hdr["INT_TIME"] == 1.98 and hdr["FRAMETIM"] == 2.
        d = h[1].data
        arrays = [d[k].astype(float) for k in ("TIME", "TIMECORR", "QUALITY", "FLUX")]
        xc, yc = WCS(h[2].header, naxis=2).all_world2pix(227.6988, -28.3051, 0)
    t, corr, qual, flux = arrays
    raw = t-corr
    # Replace the CCD-center delay by Earth's delay for the star, within 1.5 s of TESS.
    ra, dec = np.deg2rad([227.6988, -28.3051])
    line = np.array([np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)])
    days = np.arange(np.floor(raw.min()),np.ceil(raw.max())+.1,.25)
    pos = get_body_barycentric("earth", Time(days+2457000,format="jd",scale="tdb")).xyz.value
    btjd = raw+np.interp(raw,days, line@pos)*499.0047838/86400
    nearest = ((btjd+57000-T0+PE/2)%PE)-PE/2
    good = (qual==0)&np.isfinite(flux).all((1,2))
    off = good & (abs(nearest)>.6)
    # Median reference from outside the eclipse windows, then difference background.
    row, col = np.indices((11, 11))
    r = np.hypot(col-xc, row-yc)
    ref = np.median(flux[off], axis=0)
    delta = flux-ref
    bg = np.median(delta[:, r>2.5],axis=1)
    out = [btjd[good], (btjd[good]-t[good])*86400]
    for weight in [np.exp(-.5*(r/.68)**2)*(r<1.8), (r<1.5)*1.]:
        y = np.sum(delta[:,r<2]*weight[r<2],axis=1)-bg*weight.sum()
        # Fixed out-of-event intensity above the local background in this aperture.
        f0 = ((ref-np.percentile(ref[r>2.5],20))*weight).sum()
        assert f0>0
        out.append(1+y[good]/f0)
    if sec==11:
        with fits.open(download(0)) as h:
            assert int(h[0].header["TICID"])==61253912
            g = h[1].data
            np.testing.assert_allclose(t,g["time"],rtol=0,atol=1e-7)
            for k in ("cal_psf_flux","cal_aper_flux","TGLC_flags"):
                arrays.append(g[k].astype(float))
            out.append(np.where(arrays[-1][good]==0,.5*(arrays[-2][good]+arrays[-3][good]),np.nan))
    return np.array(out), digest(arrays)


def digest(arrays):
    h = hashlib.sha256()
    for v in arrays:
        h.update(np.where(np.isnan(v),np.nan,v).astype('<f8').tobytes())
    return h.hexdigest()


def build():
    CACHE.mkdir(parents=True,exist_ok=True)
    a = {}
    for sec in SECTORS:
        raw, key = extract(sec)
        a[f'hash{sec}'] = key
        for sector, k, duration in zip((11,38,65,65,91), CYCLES, (30,10,10/3,10/3,10/3)):
            if sec != sector:
                continue
            dt = (raw[0]+57000-T0-PE*k)*1440
            take = abs(dt)<300
            a[f't{k}'] = dt[take]
            a[f'corr{k}'] = raw[1,take]
            if k == 135:
                continue
            index = np.rint(dt/duration).astype(int)
            block = round(600/duration)
            assert len(set(index))==len(dt) and take.sum()==block
            # Reuse the exact sampling for injections into nearby complete windows.
            # Include every actual datum. Only controls must also have the TGLC alternative.
            assert np.isfinite(raw[:,take]).all()
            groups = [np.flatnonzero(take)]
            offsets = [0]
            for m in sorted(range(-23,24),key=abs):
                if abs(m)<2:
                    continue
                idx = np.searchsorted(index,index[take]+block*m)
                if max(idx)>=len(index) or not np.array_equal(index[idx],index[take]+block*m):
                    continue
                if not np.isfinite(raw[:,idx]).all():
                    continue
                groups.append(idx)
                offsets.append(m)
                if len(groups)==17:
                    break
            assert len(groups)==17
            a[f'offset{k}'] = np.array(offsets)
            a[f'y{k}'] = raw[2:,np.array(groups)].astype('f4')
    return a


ELEMENTS = np.array(CYCLES[:-1])
OFFSETS = np.arange(-55,55.001,.125)  # minute shifts from the published ephemeris


@lru_cache(None)
def kernel(width, duration, power):
    """Overlap of equal discs. Integrate 1.98 s in each 2 s frame on a 20 ms grid."""
    from scipy.signal import fftconvolve
    t = np.arange(-240000, 240001)/3000  # minutes
    b = .78  # projected minimum separation divided by the radius sum
    r = np.minimum(1, np.sqrt(b*b+(1-b*b)*(2*t/duration)**2))
    area = np.arccos(r)-r*np.sqrt(1-r*r)
    loss = (area/area.max())**power
    n = round(width*1500)
    live = np.arange(-n,n+1) % 100 != 0
    assert live.sum() == 99 * round(width*30)
    return t, fftconvolve(loss, live/live.sum(), mode="same")


def event(a, k, which=0, degree=1, window=300, duration=96, power=1., real=False):
    time = a[f't{k}']
    keep = abs(time)<window
    series = a[f'y{k}']
    lc = series[which if which < len(series) else 0][:, keep].astype(float)
    t = time[keep]
    # Project out separate levels and trends. A positive score is a dip.
    Q = np.linalg.qr(np.vander(t/window,degree+1))[0]

    def remove(x):
        return x-x@Q@Q.T

    sig = np.interp(t[None,:]-OFFSETS[:,None], *kernel(600/len(time), duration, power))
    h = remove(sig)
    norm = np.linalg.norm(h,axis=1)
    u = h/norm[:,None]
    ctl = remove(lc[1:])
    mid = len(OFFSETS)//2
    der = h[mid+8]-h[mid-8]
    # Real, whole-window noise projections on depth and timing directions.
    scale = max(np.sqrt(np.mean((ctl@v)**2)) for v in (u[mid],der/np.linalg.norm(der)))
    scale = max(scale,np.sqrt(np.mean(ctl**2)))
    z = -remove(lc[0])@u.T/scale if real else -ctl@u.T/scale
    return z, norm/scale, h, u/scale


def scores(blocks, offsets, anchor=False, span=30, step=.5):
    # Independently shift the first and last epochs and interpolate linearly in cycle.
    l,r = np.meshgrid(*[np.arange(-span,span+.01,step)]*2)
    first,last = l.ravel(),r.ravel()
    mid0 = (102*first-31*last)/71
    if anchor:
        # Triaud timing via Millward & Kunovac Table 1. No joint-ephemeris prior.
        ok = abs(mid0)<6
        first,last,mid0 = first[ok],last[ok],mid0[ok]
    times = first+(last-first)*(ELEMENTS[:,None]-31)/71
    penalty = ((mid0+.00002*1440)/(.00064*1440))**2 if anchor else np.zeros_like(first)
    gains = np.maximum(0,blocks)**2  # independent nonnegative depth per eclipse
    result = -penalty
    for j,xx in enumerate(times+offsets[:,None]):
        rate = (xx-OFFSETS[0])/.125
        idx = rate.astype(int)
        f = rate-idx
        result = result+gains[:,j,idx]*(1-f)+gains[:,j,idx+1]*f
    return result.max(axis=1)


def calibrate(a, models, size=256):
    # Resample complete ten-hour blocks, reusing sixteen per eclipse.
    trials = [event(a,k) for k in ELEMENTS]
    controls = np.array([t[0] for t in trials])
    random = np.random.default_rng(1510)
    draws = random.integers(16,size=(size,4))
    empirical = controls[np.arange(4),draws]
    print("Depth, injected curve, epoch anchor, right sign, correct and wrong by >=9")
    for depth in (.02,.04,.08):
        for j in (-1,-2):
            centers = np.rint((models[j]-OFFSETS[0])/.125).astype(int)
            extra = np.array([h[i]@u.T for (_,_,h,u),i in zip(trials,centers)])
            injected = empirical+depth*extra
            for prior in (False,True):
                gain = (scores(injected,models[-2],prior,step=1)
                        - scores(injected,models[-1],prior,step=1))
                if j == -1:
                    gain = -gain
                print(depth, "line" if j==-1 else "eccentric", prior,
                      (gain>0).sum(), (gain>=9).sum(), (gain<=-9).sum())
                if depth < .08:
                    assert abs(gain).max() < 9


def check(oc, archive=False):
    with np.load("eclipses.npz") as data:
        a = dict(data)
    if archive:
        rebuilt = build()
        assert a.keys() == rebuilt.keys()
        for k,v in rebuilt.items():
            if k.startswith("hash"):
                assert v==a[k], k
            else:
                np.testing.assert_allclose(v,a[k],rtol=0,atol=2e-6,equal_nan=True)
    assert np.min(abs(a["t135"])) > 120
    # Remove the integrator's sub-second massless residual by using an exact line.
    models = oc.copy()
    models[-1] = 0
    np.testing.assert_allclose(models[-2], [-7.533, 1.739, .453, .906], atol=.005, rtol=0)
    x = np.column_stack((ELEMENTS, np.ones(len(ELEMENTS))))
    residual = models[-2] - x @ np.linalg.lstsq(x, models[-2], rcond=None)[0]
    print("Eccentric offsets, minutes", np.round(models[-2], 3),
          "length after linear correction", np.linalg.norm(residual))
    assert abs(np.linalg.norm(residual) - 4.434) < .005
    calibrate(a,models)
    print("Cycle, center (min), one-unit interval, depth (%) and control RMS timing at 4%")
    rows = []
    for k in ELEMENTS:
        z,norm,_,_ = event(a,k,real=True)
        loss = np.maximum(0,z)**2
        region = OFFSETS[loss>=loss.max()-1]
        control, _, h, u = event(a,k)
        shifts = OFFSETS[(control+.04*h[440]@u.T).argmax(1)]
        rows.append([OFFSETS[loss.argmax()], region[0], region[-1], 100*z[440]/norm[440],
                     np.sqrt(np.mean(shifts**2))])
        print(k, np.round(rows[-1], 3))
        if k == 31:
            assert region.min() <= models[-2,0] < region.max()
            for which in (1, 2):
                y, n, _, _ = event(a,k,which=which,real=True)
                print("Alternative", which, "offset and depth (%)",
                      OFFSETS[y.argmax()], 100*y[440]/n[440])
    np.testing.assert_allclose(rows, [[-.5,-8,6.25,4.29,4.60],[-1,-14,12.625,2.53,10.45],
                                     [4.875,-4.75,14.875,2.76,8.10],[-.25,-6.875,5.25,3.97,4.83]],
                               rtol = 0, atol=.01)
    for options in [{},dict(which=1),dict(which=2),dict(degree=2),dict(window=180),
                    dict(duration=80),dict(duration=112),dict(power=.7),dict(power=1.5)]:
        z = np.array([event(a,k,real=True,**options)[0] for k in ELEMENTS])[None]
        for prior in (False,True):
            costs = -np.array([scores(z,m,prior)[0] for m in models])
            diff = costs-costs[-1]
            print(options,prior,"vs line, eccentric and circular min/max",
                  np.round([diff[-2],diff[:-2].min(),diff[:-2].max()],3))
            assert np.max(abs(diff))<2
            if not options:
                np.testing.assert_allclose([diff[:-2].min(), diff[:-2].max()],
                                           [-.015, .016] if prior else [-.010, .013],
                                           atol=.002, rtol=0)
                assert abs(diff[-2] - (.89 if prior else .21)) < .01
                longer = [scores(z, m, prior, span=45, step=.25)[0] for m in models[-2:]]
                assert abs(longer[1] - longer[0] - diff[-2]) < .005


if __name__ == "__main__":
    import argparse
    from verify import data
    from physics import nights
    import polar
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    check(polar.check(*nights(data())), archive=args.archive)
