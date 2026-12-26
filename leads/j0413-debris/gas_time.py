"""Retrospective tests of the automated interacting-binary classification."""

import json

import numpy as np
import pandas as pd
from astropy.timeseries.periodograms.lombscargle.implementations.utils import trig_sum
from gas_spx import P


def optical(seed=4201, repeats=199):
    a = pd.read_csv(P / "ztf.csv")
    b = a[a.catflags == 0].copy()
    b["delta"] = b.mag - b.groupby("oid").mag.transform("median")
    t = b.hjd.values - b.hjd.min()
    nights, idx = np.unique(np.floor(b.mjd), return_inverse=True)
    y = b.delta.to_numpy()
    report = dict(
        all=len(a),
        clean=len(b),
        nights=len(nights),
        mjd=[b.mjd.min(), b.mjd.max()],
        peaks=[min(y), max(y)],
        bright=int(sum(y <= -0.5)),
        all_bright=int((a.mag - a.groupby("oid").mag.transform("median") <= -0.5).sum()),
    )
    rng = np.random.default_rng(seed)
    for days in [1, 3, 10, 30]:
        starts = rng.uniform(0, t.max() - days, 20000)
        # Each injected one-mag event must brighten two different exposures by >=0.5.
        times = np.sort(t[y <= 0.5])
        hits = np.searchsorted(times, starts + days) - np.searchsorted(times, starts)
        report[f"hit_{days}d"] = np.mean(hits >= 2)
    w = 1 / (b.magerr.values**2 + 0.02**2)
    w /= w.sum()
    # Joint g,r sinusoid, one free baseline per ZTF object. Profile out intercepts once.
    masks = [b.oid.values == k for k in np.unique(b.oid)]

    def centered(x):
        z = x.copy()
        for m in masks:
            z[m] -= (w[m] @ x[m]) / w[m].sum()
        return z

    y = centered(y)
    df = 1 / (4 * t.max())
    start = int(np.ceil(1 / df))
    n = int(np.floor(144 / df)) + 1

    def tr(z, harm=1):
        s, c = trig_sum(t, z, df, n, freq_factor=harm, oversampling=5, Mfft=12)
        return s[start:], c[start:]

    s2, c2 = tr(w, 2)
    ss, cc, sc = (1 - c2) / 2, (1 + c2) / 2, s2 / 2
    for m in masks:
        sw, cw = tr(m * w)
        norm = w[m].sum()
        ss -= sw**2 / norm
        cc -= cw**2 / norm
        sc -= sw * cw / norm
    det = ss * cc - sc**2

    def scan(res):
        s, c = tr(w * res)
        gain = (cc * s * s + ss * c * c - 2 * sc * s * c) / det
        i = np.argmax(gain)
        return gain[i] / (w @ res**2), (start + i) * df

    power, freq = scan(y)
    theta = 2 * np.pi * freq * t
    A = np.stack([centered(np.sin(theta)), centered(np.cos(theta))], axis=1)
    coef = np.linalg.solve((A.T * w) @ A, A.T @ (w * y))
    direct = (w @ (A @ coef) ** 2) / (w @ y**2)
    assert abs(direct - power) < 1e-5
    null = []
    for _ in range(repeats):
        signs = rng.choice([-1.0, 1.0], size=len(nights))
        null.append(scan(centered(signs[idx] * y))[0])
    report.update(
        seed=seed,
        trials=n - start,
        grid_per_day=df,
        power=power,
        direct=direct,
        frequency_per_day=freq,
        semiamplitude=np.linalg.norm(coef),
        night_flips=repeats,
        above=int(sum(null >= power)),
        q95=np.percentile(null, 95),
    )
    return report


from astropy.io import fits
from gas_sample import STANDARDS
from gas_spx import ARC, DEC, RA
from source import CONTROL, TARGET, F


def arr(s):
    if pd.isna(s) or s == "()":
        return np.array([])
    return np.fromstring(s.strip("()"), sep=",")


def xp_measure(t, degree=2, width=0.85):
    # Retrospective *contrast* on instrumental RP samples. Local dispersion and
    # centres from GaiaXPy 3 wl_to_pwl. One dispersed sample is about 123 A.
    # Equal weights within a window avoid weighting downward fluctuations more.
    vals = []
    for r in t.sort_values("rp_obs_time").itertuples():
        if not isinstance(r.rp_flux, str) or (int(r.rp_ccd_proc_flags) & 128):
            continue
        w, y, s = map(arr, (r.rp_pseudo_wavelength, r.rp_flux, r.rp_flux_error))
        ok = np.isfinite(w + y + s) & (s > 0) & (abs(w - 36.78) < 6)
        ok[arr(r.rp_masked_samples).astype(int)] = False
        if ok.sum() < 9:
            continue
        x = w[ok]
        p = np.exp(-0.5 * ((x[:, None] - [36.21, 36.66, 37.55]) / width) ** 2).mean(1) / (
            np.sqrt(2 * np.pi) * width
        )
        X = np.column_stack([np.vander(x - 36.78, degree + 1, increasing=True), p])
        if np.linalg.cond(X) > 5000:
            continue
        inv = np.linalg.pinv(X)
        z = inv @ y[ok]
        vals.append([r.rp_obs_time, z[0], z[-1], np.sum((inv[-1] * s[ok]) ** 2)])
    if len(vals) < 6:
        return dict(usable=len(vals))
    t, c, h, v = np.array(vals).T
    # Ratio of sums. Subtracting a continuum from a small window is not a
    # flux-calibrated EW. Trial strength includes the local throughput.
    area = 123.0
    groups = np.cumsum(np.r_[True, np.diff(t) > 1])

    def contrast(use):
        return h[use].sum() * area / c[use].sum()

    amp = contrast(t == t)
    other = np.array([contrast(groups != i) for i in np.unique(groups)])
    jk = np.std(other) * np.sqrt(max(0, len(other) - 1))
    formal = np.sqrt(v.sum()) * area / c.sum()
    return dict(
        usable=len(t),
        groups=len(other),
        t_range=[t.min(), t.max()],
        contrast=amp,
        formal=formal,
        jack=jk,
        error=max(jk, formal),
    )


def earlier(ew):
    samples = {}
    files = {
        TARGET: "J0413",
        **{s: "comparison" for s in CONTROL},
        **{str(v): k for k, v in STANDARDS.items()},
    }
    for sid, label in files.items():
        path = F / ("EPOCH_SPECTRUM_XP.csv" if sid == TARGET else sid + ".csv")
        t = pd.read_csv(path, dtype={"source_id": str})
        assert set(t.source_id) == {sid}
        samples[sid] = dict(label=label, visits=len(t), **xp_measure(t))
    tar = samples[TARGET]
    b = [x for x in samples.values() if x["label"] == "comparison" and "contrast" in x]

    def estimate(t):
        return np.array([x["contrast"] for x in t])

    bias = np.median(estimate(b))
    for x in samples.values():
        if "contrast" in x:
            x["z"] = (x["contrast"] - bias) / x["error"]
    noise = np.std(estimate(b), ddof=1)
    # Residual scatter of matched stars covers photon noise and spectral mismatch.
    # Avoid shrinking it based on the central part alone.
    floor = np.hypot(max(noise, tar["error"]), noise / np.sqrt(len(b)))
    known = [x for x in samples.values() if x["label"] not in ("J0413", "comparison") and "z" in x]
    test = pd.read_csv(F / "EPOCH_SPECTRUM_XP.csv")
    return dict(
        stars=samples,
        bias=bias,
        scatter=noise,
        target_adjusted=tar["contrast"] - bias,
        scale=floor,
        expected_snr=ew / floor,
        comparison_above3=sum(x["z"] >= 3 for x in b),
        known_above3=sum(x["z"] >= 3 for x in known),
        raw_sensitivity=[
            dict(degree=d, width=w, **xp_measure(test, d, w))
            for d, w in [(1, 0.85), (3, 0.85), (2, 0.65), (2, 1.1)]
        ],
    )


def gaia_epoch(frequency, amplitude):
    g = pd.read_csv(F / "gaia4.csv", dtype={"source_id": str})
    meta = g[g.source_id == TARGET].iloc[0]
    par = meta.parallax
    error = meta.parallax_error
    bias = meta.tentative_parallax_bias
    pc = 1e3 / (par + np.array([1, 0, -1]) * error)
    keys = "source_id ra dec ref_epoch pmra pmdec parallax parallax_error tentative_parallax_bias ruwe ipd_frac_multi_peak phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag phot_variable_flag phot_variable_score".split()
    report = dict(
        source=meta[keys].to_dict(),
        pc=pc,
        ly=3.26156 * pc,
        ly_bias_subtracted=3261.56 / (par - bias),
        MG=meta.phot_g_mean_mag - 5 * np.log10(pc / 10),
    )
    e = pd.read_csv(F / "EPOCH_PHOTOMETRY.csv")
    c = pd.read_csv(F / "EPOCH_PHOTOMETRY_CCD.csv")
    assert set(e.source_id) == set(c.source_id) == {int(TARGET)}
    assert set(c.transit_id) == set(e.transit_id)
    peak = e.loc[e.g_mag.idxmin()]
    rows = []
    for r in c.itertuples():
        t, y, s = map(arr, (r.af_obs_time, r.af_flux, r.af_flux_error))
        flags = arr(r.phot_ccd_proc_flags)[1:10].astype(int)
        good = np.isfinite(y + t + s) & (s > 0) & (y > 0) & (flags == 0)
        if r.transit_id == peak.transit_id:
            report["brightest"] = dict(
                id=str(r.transit_id),
                G=peak.g_mag,
                AF9=arr(r.af_mag)[-1],
                flag=flags[-1],
                median=np.nanmedian(arr(r.af_mag)),
            )
        if good.sum() < 4:
            continue
        rows.append(
            [
                np.mean(t[good]),
                np.mean(y[good]),
                np.sqrt(np.sum(s[good] ** 2)) / good.sum(),
                good.sum(),
            ]
        )
    t, flux, err, n = np.array(sorted(rows)).T
    # No transfer of absolute phase between HJD ZTF and Gaia TCB.
    # Fit the single published ZTF trial with independent phase and visit means.
    w = 1 / ((err / flux) ** 2 + 0.005**2)
    y = -2.5 * np.log10(flux / np.median(flux))
    ph = 2 * np.pi * frequency * (t - t.min())
    X = np.column_stack([np.ones(len(t)), np.sin(ph), np.cos(ph)])
    Q = np.linalg.solve((X.T * w) @ X, X.T * w)[1:]
    groups = np.cumsum(np.r_[True, np.diff(t) > 1]) - 1
    rng = np.random.default_rng(72313)
    sim = rng.choice([-1, 1], (16384, groups.max() + 1))[:, groups] * (y - np.average(y, weights=w))
    null = sim @ Q.T
    threshold = np.quantile(np.linalg.norm(null, axis=1), 0.95)
    psi = rng.uniform(0, 2 * np.pi, len(null))

    def detect(a):
        model = a * np.sinc(frequency * 40 / 86400) * np.stack([np.sin(psi), np.cos(psi)], 1)
        return np.mean(np.linalg.norm(null + model, axis=1) > threshold)

    report["g"] = dict(
        total=len(c),
        visits=len(t),
        ccd_count=n.sum(),
        groups=groups.max() + 1,
        visit_range=[min(y), max(y)],
        rms=np.std(y),
        af_span_days=np.ptp(t),
        cycle_day=frequency,
        semi_mag=np.linalg.norm(Q @ y),
        null_above=np.sum(np.linalg.norm(null, axis=1) >= np.linalg.norm(Q @ y)),
        draws=len(null),
        threshold=threshold,
        hit_ztf=detect(amplitude),
        hit_002=detect(0.02),
    )
    return report


def xray():
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.wcs import WCS
    from astropy_healpix import HEALPix
    from scipy.special import gammaincc, gammainccinv

    hp = HEALPix(nside=65536, order="nested", frame="icrs")
    center = SkyCoord(RA - 0.03715 * 4.2 / ARC[0], DEC - 0.03764 * 4.2 / 3600, unit="deg")
    points = [center, *center.directional_offset_by(np.arange(12) * 30 * u.deg, 3 * u.arcmin)]
    keys = [int(hp.skycoord_to_healpix(p)) for p in points]
    out = {}
    for band in ["024", "023"]:

        def path(k):
            return F / f"em01_065084_{band}_{k}_c010.fits.gz"

        with fits.open(path("UpperLimitTab"), memmap=False) as h:
            ecf = h[1].header["ECF"]
            d = h[1].data
            take = d[np.isin(d["healpix"], keys)]
            found = {int(c["healpix"]): {k: c[k].item() for k in d.names} for c in take}
            assert len(found) == len(keys)
            rows = [found[k] for k in keys]
        row = rows[0]
        b = row["Bkg_counts"]
        k = row["Counts"] + 1
        scale = 0.75 * ecf * row["Exposure"]
        limits = (gammainccinv(k, np.array([0.1, 0.05, 0.0013]) * gammaincc(k, b)) - b) / scale
        assert np.isclose(limits[-1], row["UL_B"], rtol=0.001, atol=0)
        report = dict(
            apertures=rows,
            ecf=ecf,
            rate=limits * ecf,
            flux=limits,
            luminosity=limits * 4 * np.pi * (1000 / 4.7027144 * 3.08567758e18) ** 2,
        )
        for kind in ["Image", "ExposureMap"]:
            with fits.open(path(kind)) as h:
                wc = WCS(h[0].header, naxis=2)
                x, y = np.rint(wc.all_world2pix([[center.ra.deg, center.dec.deg]], 0)[0]).astype(
                    int
                )
                yy, xx = np.mgrid[y - 35 : y + 36, x - 35 : x + 36]
                sep = center.separation(wc.pixel_to_world(xx, yy)).arcsec
                z = h[0].data[yy, xx].astype(float)
                if kind == "Image":
                    report["counts_20_30_40_50"] = [int(z[sep < r].sum()) for r in [20, 30, 40, 50]]
                    report["nearest"] = float(sep[z > 0].min())
                    report["dates"] = [h[0].header["DATE-OBS"], h[0].header["DATE-END"]]
                else:
                    report["exposure"] = np.median(z[sep < 20])
        out[band] = report
    return out


if __name__ == "__main__":
    report = optical()
    (P / "ztf.json").write_text(json.dumps(report, default=lambda v: v.tolist()))
    print(report)
