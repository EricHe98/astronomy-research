"""Photometric challenge, fixed clocks from spectra. Brightness in magnitudes."""

import sys

import numpy as np
import pandas as pd
from archive import P
from astropy.coordinates import SkyCoord
from astropy.timeseries import LombScargle
from follow import NAMES, Z
from orbits import PAL, bjd
from scipy.linalg import qr

# Retain the historical near-duplicate trials. Use the final daily aliases.
PER = {
    "J0831": [85.67883, 85.679271, 62.568, 62.64, 19.50399, 80.85449, 91.11641, 85.77912, 19.18382],
    "J0657": [34.568307, 211.112702, 18.22743, 217.06246, 188.54469, 166.64846],
}


def analyze(name, source, t, mag, error, labels):
    groups, grp = np.unique(labels, return_inverse=True)
    X = np.eye(len(groups))[grp]
    dt = t - 59276.0
    shifts = np.unique(np.floor(t), return_inverse=True)[1]
    w = 1 / np.hypot(error, 0.005)
    Q = qr(w[:, None] * X, mode="economic")[0]

    def detrend(d):
        return d - Q @ (Q.T @ d)

    y = detrend(w * mag)
    n = shifts.max() + 1
    print(name, source, len(y), n, "days; residual scatter (mag)", np.std(y / w))
    rng = np.random.default_rng(11038)
    signs = rng.choice([-1.0, 1.0], size=(16384, n))
    result = []
    null_p = []
    for period in PER[name]:
        for mult in [1, 2]:
            freq = 1440.0 * mult / period
            arg = 2 * np.pi * dt * freq
            A = detrend(w[:, None] * np.stack((np.sin(arg), np.cos(arg)), axis=1))
            R = np.linalg.inv(A.T @ A) @ A.T
            coef = R @ y
            blocks = np.array([np.bincount(shifts, weights=row * y) for row in R])
            draws = signs @ blocks.T
            amp = np.linalg.norm(coef)
            sim = np.linalg.norm(draws, axis=1)
            p = (1 + np.sum(sim >= amp)) / (1 + len(sim))
            # Approximate upper scale from a 95% disk for the two coefficients.
            # Use residuals after removing the fitted wave, one sign per day.
            residual = y - A @ coef
            by_day = np.array([np.bincount(shifts, weights=row * residual) for row in R])
            radius = np.quantile(np.linalg.norm(signs @ by_day.T, axis=1), 0.95) * np.sqrt(
                n / (n - 1)
            )
            # Trial phase and recovery measure within each held-out light curve.
            phi = rng.uniform(0, 2 * np.pi, len(sim))
            phase = np.stack((np.cos(phi), np.sin(phi)), axis=1)
            proj = (draws * phase).sum(1)
            threshold = np.quantile(sim, 0.99)
            need = -proj + np.sqrt(np.maximum(0, proj**2 + threshold**2 - sim**2))
            # A draw already above threshold needs zero added signal, even
            # when its noise vector points away from the injected direction.
            need = np.where(sim >= threshold, 0.0, need)
            # Compare the smallest marginal tail rank using the same day signs
            # for every period and harmonic (plus the observed assignment).
            values = np.r_[amp, sim]
            null_p.append((len(values) - np.searchsorted(np.sort(values), values)) / len(values))
            result.append(
                dict(
                    period=period,
                    mult=mult,
                    amp=amp,
                    upper95=amp + radius,
                    prob=p,
                    noise99=threshold,
                    amp90=np.quantile(need, 0.9),
                )
            )
    output = pd.DataFrame(result)
    print(output.round(6).to_string(index=False))
    output.to_csv(Z / (name + "_" + source + "_test.csv"), index=False, lineterminator="\n")
    ls = LombScargle(t, y / w, 1 / w, fit_mean=True)
    freq, power = ls.autopower(
        minimum_frequency=0.1, maximum_frequency=160.0, samples_per_peak=5, method="fast"
    )
    ix = np.where((power[1:-1] > power[:-2]) & (power[1:-1] > power[2:]))[0] + 1
    ix = ix[np.argsort(-power[ix])[:10]]
    print("Exploratory periods", 1440 / freq[ix], "power", power[ix][:3])
    smallest = np.min(null_p, axis=0)
    record = dict(
        family_min_p=float(smallest[0]),
        family_p=float(np.mean(smallest <= smallest[0])),
        family_size=len(null_p),
        raw_used=int(len(y)),
        days=int(n),
        scatter_mag=np.std(y / w),
        trials=output.to_dict("records"),
        exploratory_min=(1440 / freq[ix]).tolist(),
        power=power[ix].tolist(),
    )
    if name == "J0831":
        # Secondary phase test. Define zero at maximum receding velocity.
        from orbits import estimate, observations

        z = estimate(observations(3076962575704962176, "raw"), 85.679271)
        rng = np.random.default_rng(126)
        draws = rng.multivariate_normal(np.r_[z["coef"], z["P"]], z["cov"], 2048)

        def fixed(c, s, p):
            phi = 2 * np.pi * dt * 1440 / p - np.arctan2(s, c)
            X = detrend(w[:, None] * np.column_stack((np.cos(phi), -np.cos(2 * phi))))
            return np.linalg.solve(X.T @ X, X.T)

        R = fixed(*z["coef"][:2], z["P"])
        a = R @ y
        blocks = np.array([np.bincount(shifts, weights=row * y) for row in R])
        noise = signs @ blocks.T
        dist = [fixed(row[0], row[1], row[-1]) @ y for row in draws]
        record["phase_test"] = dict(
            beaming_tide=a.tolist(),
            two_sided_p=((1 + (abs(noise) >= abs(a)).sum(0)) / (1 + len(noise))).tolist(),
            conditional_16_50_84=np.quantile(dist, [0.16, 0.50, 0.84], axis=0).tolist(),
        )
        print("signed beaming/ellipsoidal check", record["phase_test"])
    import json

    (Z / (name + "_" + source + "_test.json")).write_text(
        json.dumps(record, indent=2, allow_nan=False), encoding="utf8"
    )
    return output


def ztf(key):
    name = NAMES[key]
    pos = pd.read_parquet(P / "sample.parquet").query("source_id==@key").iloc[0]
    a = pd.read_csv(Z / (name + "_ztf.csv"))
    x = a[(a.catflags == 0) & np.isfinite(a.mag + a.magerr) & (a.magerr > 0)].copy()
    x = x[x.groupby("oid").oid.transform("size") >= 15]
    x = x.drop_duplicates(["expid", "filtercode"], keep=False)
    print(name, "raw", len(a), "clean", len(x))
    if len(x) < 30:
        return
    # This API's MJD is the shutter start. Its heliocentric JD is mid-exposure.
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time

    sky = SkyCoord(pos.ra, pos.dec, unit="deg")
    t = bjd(x.mjd + x.exptime / 172800, PAL, sky, "utc")
    h = Time(x.hjd.to_numpy() - 2400000.5, format="mjd", scale="utc").tdb
    check = (
        h.mjd
        + get_body_barycentric("sun", h).xyz.value.T @ sky.cartesian.xyz.value * 499.004784 / 86400
    )
    assert np.max(np.abs(t - check)) * 86400 < 0.1
    return analyze(name, "ztf", t, x.mag.to_numpy(), x.magerr.to_numpy(), x.oid.to_numpy())


def gaia(key):
    from astropy.time import Time

    name = NAMES[key]
    a = pd.read_csv(Z / (name + "_gaia.csv"))
    assert (a.source_id == key).all()
    x = a[
        np.isfinite(a.g_mag + a.g_obs_time + a.g_flux_over_error)
        & (a.g_n_obs >= 4)
        & (a.g_flux_over_error > 0)
    ]
    t = Time(55197.0 + x.g_obs_time.to_numpy(), format="mjd", scale="tcb").tdb.mjd
    return analyze(
        name,
        "gaia",
        t,
        x.g_mag.to_numpy(),
        1.0857362 / x.g_flux_over_error.to_numpy(),
        np.zeros(len(x)),
    )


if __name__ == "__main__":
    for key, name in NAMES.items():
        if "gaia" in sys.argv and (Z / (name + "_gaia.csv")).is_file():
            gaia(key)
        if "ztf" in sys.argv and (Z / (name + "_ztf.csv")).is_file():
            ztf(key)

# Extension: TESS


# Extended prospective check, registered after the spectroscopic solution.
def cut(sector, secondary=False):
    import io
    import zipfile

    import requests

    ra, dec = (104.4979811, -5.08175495) if secondary else (127.78298583, 0.22536637)
    f = Z / (("J0657_" if secondary else "") + f"tess_{sector}.fits")
    if not f.exists():
        params = dict(ra=ra, dec=dec, x=13, y=13, units="px", sector=sector)
        r = requests.get(
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut", params=params, timeout=(18, 180)
        )
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as data:
            names = [k for k in data.namelist() if k.endswith(".fits")]
            assert len(names) == 1
            chunk = data.read(names[0])
            assert chunk.startswith(b"SIMPLE")
            f.write_bytes(chunk)
    return f


def science_digest(h):
    """Hash only reduction inputs. Ignore FITS creation dates, padding and history."""
    from hashlib import sha256

    from astropy.wcs import WCS

    digest = sha256()

    def add(key, vals, dtype):
        a = np.array(vals, dtype=dtype, order="C", copy=True)
        if a.dtype.kind == "f":
            a[np.isnan(a)] = np.nan
        digest.update(f"{key}:{a.dtype.str}:{a.shape}|".encode("ascii"))
        digest.update(a.tobytes())

    for key in ["TIME", "TIMECORR", "QUALITY", "FLUX"]:
        add(key, h[1].data[key], "<i8" if key == "QUALITY" else "<f8")
    hd = h[1].header
    add(
        "geometry",
        [h[0].header["SECTOR"], hd["BJDREFI"], hd["TIMEDEL"], hd["2CRV5P"], hd["1CRV5P"]],
        "<f8",
    )
    digest.update(hd["TIMESYS"].encode("ascii"))
    header = WCS(h[2].header).to_header(relax=True)
    for key in sorted(header):
        digest.update(f"{key}={header[key]}|".encode("ascii"))
    return digest.hexdigest()


def sector_data(n, clip=True, secondary=False):
    from archive import sha
    from astropy.coordinates import get_body_barycentric
    from astropy.io import fits
    from astropy.time import Time
    from astropy.wcs import WCS
    from scipy.special import ndtr

    f = cut(n, secondary)
    ra, dec = (104.4979811, -5.08175495) if secondary else (127.78298583, 0.22536637)
    pos = SkyCoord(ra, dec, unit="deg")
    with fits.open(f) as h:
        assert h[0].header["SECTOR"] == n
        d = h[1].data
        hd = h[1].header
        good = (d["QUALITY"] == 0) & np.isfinite(d["TIME"] + d["TIMECORR"])
        w = WCS(h[2].header)
        x, y = w.all_world2pix([[pos.ra.deg, pos.dec.deg]], 0)[0]
        row = hd["2CRV5P"] + y
        col = hd["1CRV5P"] + x
        stats = dict(
            sector=n,
            sha=sha(f),
            science_sha256=science_digest(h),
            total=len(d),
            quality0=int(good.sum()),
            detector_row=row,
            detector_col=col,
        )
        if not (1 <= row <= 2048 and 45 <= col <= 2092):
            return stats, None
        assert hd["TIMESYS"] == "TDB" and hd["BJDREFI"] == 2457000
        dt = hd["TIMEDEL"] * 1440
        t = d["TIME"][good] - d["TIMECORR"][good] + 56999.5
        # Replace camera boresight correction by projected Earth vector.
        bc = (
            get_body_barycentric("earth", Time(t, format="mjd", scale="tdb")).xyz.value.T
            @ pos.cartesian.xyz.value
        )
        t += bc * 499.004784 / 86400
        F = d["FLUX"][good].astype(float)
    yy, xx = np.indices(F.shape[1:])
    rad = np.hypot(xx - x, yy - y)
    # Subtract a local sky estimate, retaining neighbors as an explicit limitation.
    sky = np.nanmedian(F[:, (rad > 3.5) & (rad < 5.5)], axis=1)
    aperture = rad < 2.0
    total = F[:, aperture].sum(1) - aperture.sum() * sky

    def throughput(sig):
        return np.sum(
            (
                (ndtr((xx + 0.5 - x) / sig) - ndtr((xx - 0.5 - x) / sig))
                * (ndtr((yy + 0.5 - y) / sig) - ndtr((yy - 0.5 - y) / sig))
            )[aperture]
        )

    ok = np.isfinite(total + sky)
    t, total, sky = t[ok], total[ok], sky[ok]
    groups = np.floor(t).astype(int)
    # Center on both sides: project data and each template on identical daily nuisance terms.
    pieces = []
    for g in np.unique(groups):
        i = np.where(groups == g)[0]
        if len(i) < 12:
            continue

        def regress(ix):
            base = np.column_stack(
                [np.ones(len(ix)), t[ix] - g - 0.5, sky[ix] - np.median(sky[ix])]
            )
            Q = np.linalg.qr(base, mode="reduced")[0]
            return Q, total[ix] - Q @ (Q.T @ total[ix])

        Q, res = regress(i)
        sig = 1.4826 * np.median(abs(res - np.median(res)))
        ix = i[abs(res - np.median(res)) <= 6 * sig] if clip else i
        if len(ix) < 12:
            continue
        Q, res = regress(ix)
        pieces.append((t[ix], dt, Q, res, throughput(0.8)))
    stats.update(
        used=sum(len(p[0]) for p in pieces),
        days=len(pieces),
        duration_min=dt,
        median_rate=np.median(total),
        aperture_pixels=int(aperture.sum()),
        assumed_fractions=[throughput(k) for k in [0.6, 0.8, 1.0]],
    )
    return stats, pieces


def tess():
    import json
    from pathlib import Path

    from orbits import estimate

    doc = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf8"))["J0831"]
    a = pd.DataFrame(doc["nominal_data"])
    records = {}
    blocks = []
    sector = []
    for n in [7, 34, 61, 88]:
        status, pieces = sector_data(n)
        records[str(n)] = status
        print(status, flush=True)
        if pieces:
            sector.extend([n] * len(pieces))
            blocks += pieces
    sector = np.array(sector)
    rng = np.random.default_rng(531735)
    signs = rng.choice([-1.0, 1.0], size=(32768, len(blocks)))
    response = []
    # Per-day Gaussian noise scale from residuals with a sector-median lower bound.
    scales = np.array([np.std(d[3], ddof=3) for d in blocks])
    for n in np.unique(sector):
        scales[sector == n] = np.maximum(scales[sector == n], np.median(scales[sector == n]))

    def solve(beta):
        c, s, p = beta[0], beta[1], beta[-1]
        cross = []
        vectors = []
        for (t, dt, Q, y, frac), noise in zip(blocks, scales):
            ph = 2 * np.pi * (t - 59276) * 1440 / p - np.arctan2(s, c)
            X = (
                np.column_stack(
                    [-np.cos(ph) * np.sinc(dt / p), np.cos(2 * ph) * np.sinc(2 * dt / p)]
                )
                * frac
            )
            X -= Q @ (Q.T @ X)
            cross.append(X.T @ X / noise**2)
            vectors.append(X.T @ y / noise**2)
        cross = np.array(cross)
        vectors = np.array(vectors)
        chunks = vectors @ np.linalg.inv(cross.sum(0))
        return cross, vectors, chunks

    choices = [v[0] for v in doc["overview"]["joint"]["peaks"]["(60, 360)"][:3]] + [
        doc["fits"]["rounded_paper"]["P"]
    ]
    nulls = []
    for p in choices:
        z = estimate(a, p)
        b = np.r_[z["coef"], p]
        cross, vec, B = solve(b)
        amp = B.sum(0)
        se = np.sqrt(np.sum(B**2, axis=0))
        pred = signs @ B
        nulls.append(abs(pred / se))
        rows = {}
        for n in np.unique(sector):
            sel = sector == n
            C = vec[sel] @ np.linalg.inv(cross[sel].sum(0))
            rows[str(n)] = dict(amplitude=C.sum(0).tolist(), se=np.sqrt((C * C).sum(0)).tolist())
        draws = rng.multivariate_normal(b, z["cov"], 256)
        sensitivity = np.array([solve(beta)[2].sum(0) for beta in draws])
        response.append(
            dict(
                period=p,
                amplitude=amp.tolist(),
                day_error=se.tolist(),
                abs_ratio=abs(amp / se).tolist(),
                by_sector=rows,
                at_local_clock_quantiles=np.quantile(
                    sensitivity, [0.16, 0.5, 0.84], axis=0
                ).tolist(),
            )
        )
    maxstat = np.max(np.concatenate(nulls, axis=1), axis=1)
    for record in response:
        record["family_p"] = [
            (1 + int((maxstat >= r).sum())) / (1 + len(maxstat)) for r in record["abs_ratio"]
        ]
        print(record, flush=True)
    zz = np.quantile(maxstat, 0.99)
    need = (zz + 1.28155) * np.array(response[0]["day_error"])
    output = dict(
        sectors=records,
        trials=response,
        z99=zz,
        need90_rate=need.tolist(),
        need90_mmag_for_T18=(need * 1086 / 10 ** (0.4 * (20.44 - 18))).tolist(),
    )
    print(output["need90_mmag_for_T18"])
    (Z / "tess.json").write_text(
        json.dumps(output, allow_nan=False, indent=2), encoding="utf8", newline="\n"
    )


def eclipse_limit():
    """Retrospective TESS challenge to ordinary companions. No cut on target flux."""
    import json
    from pathlib import Path

    from scipy.ndimage import uniform_filter1d
    from scipy.optimize import brentq

    doc = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf8"))["J0831"]
    ps = [r[0] for r in doc["overview"]["joint"]["peaks"]["(60, 360)"][:3]]
    m1 = 0.15
    K = 141.72
    gm = 1.3271244e11
    r1 = np.sqrt(gm * m1 / 10**0.93) / 695700
    table = (Z / "BHAC15_iso.ukidss").read_text()
    part = next(part for part in table.split("t (Gyr) =")[1:] if float(part.splitlines()[0]) == 5)
    grid = np.loadtxt(
        [
            line
            for line in part.splitlines()[1:]
            if line.strip() and not line.strip().startswith("!")
        ]
    )

    def sizes(m, p):
        a = (gm * (m1 + m) * (p * 60 / (2 * np.pi)) ** 2) ** (1 / 3) / 695700
        q = (m / m1) ** (1 / 3)
        return (
            a,
            np.interp(m, grid[:, 0], grid[:, 4]),
            a * 0.49 * q * q / (0.6 * q * q + np.log1p(q)),
        )

    def loss(p, angle):
        si = np.sin(np.deg2rad(angle))
        mf = K**3 * p * 60 / (2 * np.pi * gm)
        m = brentq(lambda m: (m * si) ** 3 / (m + m1) ** 2 - mf, 0.08, 0.5)
        a, r2, rl = sizes(m, p)
        # Uniform projected disk. Phase zero here means inferior conjunction of the companion.
        ang = np.arange(8192) * 2 * np.pi / 8192
        d = a * np.sqrt(1 - (np.maximum(0.0, np.cos(ang)) * si) ** 2)
        area = np.zeros_like(d)
        area[d < abs(r2 - r1)] = min(r2 / r1, 1.0) ** 2
        sel = (abs(r2 - r1) <= d) & (d < r2 + r1)
        z = d[sel]
        x = (z * z + r1 * r1 - r2 * r2) / (2 * z * r1)
        y = (z * z + r2 * r2 - r1 * r1) / (2 * z * r2)
        area[sel] = (
            r1 * r1 * np.arccos(np.clip(x, -1, 1))
            + r2 * r2 * np.arccos(np.clip(y, -1, 1))
            - z * r1 * np.sqrt(np.maximum(0.0, 1 - x * x))
        ) / (np.pi * r1 * r1)
        return dict(
            m2=m,
            a_Rsun=a,
            r1=r1,
            r2=r2,
            lobe=rl,
            max_loss=area.max(),
            duration_min=(area > 0).mean() * p,
        ), area

    def trapezoids(blocks, p, duration, threshold):
        """Different injected and fitted shapes. Recompute the noise of every injected day."""
        from scipy.ndimage import uniform_filter1d

        phase = np.arange(8192) / 8192

        def integrate(curve):
            width = int(round(duration / p * len(curve) / 2)) * 2 + 1
            return uniform_filter1d(curve, width, mode="wrap")

        # Ingress and egress last four minutes in each ten-minute trapezoid.
        wave = integrate(np.clip((5 - np.minimum(phase, 1 - phase) * p) / 4, 0, 1))
        rng = np.random.default_rng(724)
        timing = rng.uniform(0, 1, 256)
        matched = np.round(128 * timing) / 128
        tests = []
        for angle, depth in [(90, 1.0), (75, 0.60), (65, 0.16)]:
            _, curve = loss(p, angle)
            profile = integrate(curve)
            proj = []
            var = []
            for t, _, Q, y, _ in blocks:
                clock = (t - 59276) * 1440 / p

                def at(template, epochs):
                    ix = np.rint(((clock[:, None] - epochs) % 1) * 8192).astype(int) % 8192
                    u = -template[ix]
                    return u - Q @ (Q.T @ u)

                X = at(profile, matched)
                injected = y[:, None] + 4 * depth * at(wave, timing)
                proj.append(np.sum(X * injected, axis=0))
                var.append(np.var(injected, axis=0, ddof=3))
            var = np.array(var)
            scores = np.array(proj) / np.maximum(var, np.median(var, axis=0))
            z = scores.sum(0) / np.sqrt((scores * scores).sum(0))
            tests.append(dict(depth=depth, detected=int(sum(z > threshold)), trials=len(z)))
        return tests

    out = {}
    for n in [7, 61, 88]:
        status, blocks = sector_data(n, clip=False)
        scatter = np.array([np.std(u[3], ddof=3) for u in blocks])
        scatter = np.maximum(scatter, np.median(scatter))
        rng = np.random.default_rng(n + 711)
        # Preserve covariances among every tested phase, shape and period in a sector.
        signs = rng.choice([-1.0, 1.0], size=(8192, len(blocks)))
        stats = []
        results = []
        signals = []
        shifts = np.arange(128) / 128
        for p in ps:
            for angle in [90, 75, 65]:
                geo, area = loss(p, angle)
                length = int(round(status["duration_min"] / p * len(area) / 2)) * 2 + 1
                blur = uniform_filter1d(area, length, mode="wrap")
                if geo["max_loss"] == 0:
                    continue
                rows = []
                wt = []
                for (t, dt, Q, y, frac), sigma in zip(blocks, scatter):
                    ph = (((t - 59276) * 1440 / p)[:, None] - shifts) % 1
                    ix = np.rint(ph * len(blur)).astype(int) % len(blur)
                    X = -blur[ix]
                    X -= Q @ (Q.T @ X)
                    rows.append((y @ X) / sigma**2)
                    wt.append(np.sum(X**2, axis=0) / sigma**2)
                B = np.array(rows) / np.sum(wt, axis=0)
                amp = B.sum(0)
                se = np.sqrt((B * B).sum(0))
                draws = signs @ B
                stats.append(np.max(draws / se, axis=1))
                signals.append((draws, se))
                results.append(
                    dict(
                        period=p,
                        i=angle,
                        geometry=geo,
                        highest_amplitude=amp.max(),
                        largest_stat=(amp / se).max(),
                        median_error=np.median(se),
                    )
                )
        maxima = np.max(stats, axis=0)
        threshold = np.quantile(maxima, 0.99)
        for result, (draws, se) in zip(results, signals):
            # Linear recovery in the matched template, retaining noise from all real days.
            result["global_p_in_sector"] = (1 + int((maxima >= result["largest_stat"]).sum())) / (
                1 + len(maxima)
            )
            need = se * threshold - np.quantile(draws, 0.10, axis=0)
            result["worst_phase_rate_for_90pct"] = need.max()
            result["worst_recovery_at_4"] = float(np.mean(draws + 4 > threshold * se, axis=0).min())
        out[str(n)] = dict(
            N=status["used"],
            days=len(blocks),
            threshold=threshold,
            tests=results,
            offgrid=trapezoids(blocks, ps[0], status["duration_min"], threshold),
        )
        print(
            n,
            threshold,
            [
                (
                    r["i"],
                    round(r["geometry"]["max_loss"], 3),
                    round(r["largest_stat"], 2),
                    round(r["worst_phase_rate_for_90pct"], 2),
                    round(r["worst_recovery_at_4"], 3),
                )
                for r in results
            ],
            flush=True,
        )
    (Z / "eclipses.json").write_text(
        json.dumps(out, indent=2, allow_nan=False), encoding="utf8", newline="\n"
    )


if __name__ == "__main__" and "tess" in sys.argv:
    tess()
    eclipse_limit()
