"""A fixed second-night test of helium at ASASSN-22gm and checks on the two spectra.

The timing selection is independent of these spectra. The split velocity and
four lines were chosen on 60558. Only 60557 tests that fixed prediction.
"""

import hashlib
import json
import time

import numpy as np
import requests
from astropy import units
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares, nnls

from timing import CACHE

iers.conf.auto_download = False
OUT = CACHE / "boss"
BASE = "/sas/dr20/spectro/boss/redux/v6_2_1/"
HASH = {
    60558: (
        "9a21937885c2b62a29e2d8d18b744440cf057999fb6f513f77ecccfc602baa6b",
        "53bbadb8f38147f93e682cd30a048ef7de4c52462ab013a16b1b5f07c4a023c6",
    ),
    60557: (
        "76518e3c6009011073bf2de74ff2cf0bfb3467405f67ef06e7070a72524b5d30",
        "054dc0a2542f29c9a6506f6f1e5b39928240f561a50a1e0899483c01e4d1732a",
    ),
}
# Vacuum wavelengths in Angstroms. Labels use approximate air wavelengths.
LINES = dict(
    zip(
        ("5876", "6678", "7065", "5016", "4471", "4922", "Ha", "Hb"),
        (5877.25, 6679.996, 7067.14, 5017.08, 4472.74, 4923.31, 6564.61, 4862.68),
    )
)
PRIMARY = tuple(LINES)[:4]
C = 299792.458
TARGET = SkyCoord(299.230125, -48.344549, unit="deg")
LCO = EarthLocation.from_geodetic(-70.7, -29.01, 2380.0)


def fetch(folder, name, digest):
    OUT.mkdir(exist_ok=True, parents=True)
    path = OUT / name
    for host in ("dr20.sdss.org", "data.sdss.org", "dev-mirror.sdss.org") * 2:
        if path.exists():
            break
        try:
            url = "https://" + host + BASE + folder + name
            with requests.get(url, timeout=(20, 180), stream=True) as r:
                r.raise_for_status()
                tmp = path.with_suffix(".part")
                with tmp.open("wb") as f:
                    for data in r.iter_content(262144):
                        f.write(data)
            if hashlib.sha256(tmp.read_bytes()).hexdigest() != digest:
                raise OSError("archive hash mismatch")
            tmp.replace(path)
        except (requests.RequestException, OSError) as exc:
            print(name, host, type(exc).__name__, flush=True)
            time.sleep(3)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    return path


def clock(h):
    forecast = json.loads((CACHE / "forecast.json").read_text())
    assert h["NEXP"] == 1 and h["EXPTIME"] == 900 and h["OBSERVAT"] == "LCO"
    t = (
        Time(h["TAI-BEG"] / 86400, format="mjd", scale="tai", location=LCO)
        + np.array([0, 450, 900]) * units.s
    )
    assert abs(h["TAI-END"] - h["TAI-BEG"] - 900) < 0.001
    bjd = (t.tdb + t.light_travel_time(TARGET)).jd
    phase = (bjd - forecast["epoch_bjd"]) * 86400 / forecast["period"] % 1
    return dict(start_utc=t.utc.isot[0], bjd_tdb=bjd.tolist(), phase=phase.tolist())


def window(spec, wavelength, outer=3600, order=1, mask=False, cut_sky=False):
    x, flux, ivar, flags, sky = spec
    vel = C * (x / wavelength - 1)
    ok = np.isfinite(flux + ivar) & (ivar > 0) & (abs(vel) <= outer)
    if mask:
        ok &= flags == 0
    if cut_sky:
        ok &= sky <= np.percentile(sky[ok], 90) if ok.any() else False
    side = ok & (abs(vel) > 2200)
    if min(sum(side & (vel < 0)), sum(side & (vel > 0))) < 7 or sum(ok & (abs(vel) < 1650)) < 33:
        return
    v = vel[ok]
    f = flux[ok].copy()
    edge = side[ok]
    w = np.minimum(ivar[ok], 4 * np.median(ivar[side]))
    design = np.vander(v / 3600, order + 1, increasing=True)
    a = design[edge] * np.sqrt(w[edge, None])
    coef = np.linalg.lstsq(a, f[edge] * np.sqrt(w[edge]), rcond=None)[0]
    z = (f[edge] - design[edge] @ coef) * np.sqrt(w[edge])
    scale = max(1.0, 1.4826 * np.median(abs(z - np.median(z))))
    w = w / scale**2
    # Same single-pixel suppression as in the selection.
    high = f[1:-1] - np.maximum(f[:-2], f[2:]) - 5 / np.sqrt(w[1:-1])
    f[1:-1] -= np.maximum(0, high)
    root = np.sqrt(w)
    q = np.linalg.qr(design * root[:, None], mode="reduced")[0]

    def project(y):
        r = y * root
        return r - (r @ q) @ q.T

    return dict(
        v=v,
        f=f,
        w=w,
        level=coef[0],
        scale=scale,
        X=design,
        project=project,
        y=project(f),
        baseline=design @ coef,
        base_cov=np.linalg.inv(a.T @ a) * scale**2,
    )


def profile(v, mean=0.0, speed=700.0, width=280.0):
    return 0.5 * sum(np.exp(-0.5 * ((v - mean - s * speed) / width) ** 2) for s in (-1, 1))


def measure(win, lam, mean=0.0, speed=700.0, width=280.0):
    m = win["project"](profile(win["v"], mean, speed, width))
    e = 1 / np.linalg.norm(m)
    score = m @ win["y"] * e
    err = e * np.sqrt(2 * np.pi) * width * lam / C
    return dict(flux=score * err, err=err, sn=score, cont=win["level"], scale=win["scale"])


def fixed(spec, all_lines=True, **opts):
    rows = {}
    for label in LINES if all_lines else PRIMARY:
        win = window(spec, LINES[label], **opts)
        if win is not None:
            rows[label] = measure(win, LINES[label])
    if any(name not in rows for name in PRIMARY):
        return dict(usable=False, lines=rows)
    sn = np.array([rows[name]["sn"] for name in PRIMARY])
    return dict(
        usable=True,
        score=sn.sum() / 2,
        count=int(sum(sn >= 2)),
        passed=bool((sn >= 2).sum() >= 3 and sn.sum() >= 10),
        lines=rows,
    )


def direct(spec):
    """Signed line area relative to sidebands including the central absorption."""
    result = {}
    for name, lam in LINES.items():
        measurements = []
        for outer, order in [(3600, 1), (3100, 1), (4350, 1), (3600, 2)]:
            w = window(spec, lam, outer=outer, order=order)
            i = abs(w["v"]) <= 1500
            dx = (1 + w["v"][i] / C) * lam * np.log(10) * 1e-4
            # Count missing core pixels separately. Never extend an edge over a gap.
            continuum = w["baseline"][i]
            f = w["f"][i]
            area = np.sum(dx * (f / continuum - 1))
            grad = -(dx * f / continuum**2) @ w["X"][i]
            err2 = np.sum((dx / continuum) ** 2 / w["w"][i]) + grad @ w["base_cov"] @ grad
            measurements.append(
                dict(
                    outer=outer,
                    order=order,
                    net_A=area,
                    formal_A=np.sqrt(err2),
                    n=int(i.sum()),
                    covered_kms=float(dx.sum() * C / lam),
                )
            )
        result[name] = measurements
    return result


def inject(spec, seed):
    """Add independent orbiting parcels to real field spectra, leaving their noise intact."""
    x, f, ivar, flags, sky = spec
    rng = np.random.default_rng(seed)
    use = (x > 5500) & (x < 7100) & (ivar > 0)
    if use.sum() < 500 or not 3 <= np.median(f[use]) <= 20:
        return
    # A continuum of radii, no Gaussian peak pair. The EW refers to 5876.
    speed = rng.uniform(650, 1150)
    velocities = (
        speed * np.cos(rng.uniform(0, 2 * np.pi, 20000)) / np.sqrt(rng.uniform(0.25, 1, 20000))
    )
    velocities += rng.uniform(-200, 200) + rng.normal(0, 130, len(velocities))
    density = np.zeros_like(x)
    edge = np.r_[
        x[0] ** 2 / np.sqrt(x[0] * x[1]),
        np.sqrt(x[1:] * x[:-1]),
        x[-1] ** 2 / np.sqrt(x[-1] * x[-2]),
    ]
    for line, ratio in zip(PRIMARY, [1, 0.65, 0.55, 0.5], strict=True):
        lam = LINES[line]
        part = (abs(x / lam - 1) < 0.012) & (ivar > 0)
        level = np.median(f[part])
        if level <= 0:
            return
        photons = np.histogram(lam * (1 + velocities / C), edge)[0]
        density += level * ratio * photons / (np.diff(edge) * len(velocities))
    return {
        str(ew): fixed((x, f + ew * density, ivar, flags, sky), False)["passed"]
        for ew in (5, 10, 20)
    }


def field(day):
    a, b = HASH[day]
    name = f"spec-106042-{day}-63050396490189932.fits"
    spec = fetch(f"spectra/daily/lite/106XXX/106042/{day}/", name, a)
    frame = fetch("fields/106XXX/106042/", f"spField-106042-{day}.fits", b)
    results = []
    with fits.open(spec) as h, fits.open(frame) as g:
        assert all(z[0].header["MJD"] == day and z[0].header["VACUUM"] for z in (h, g))
        meta = h[2].data[0]
        assert int(meta["SDSS_ID"]) == 112109926 and int(meta["CATALOGID"]) == 63050396490189932
        center = SkyCoord(meta["FIBER_RA"], meta["FIBER_DEC"], unit="deg")
        offset = center.separation(TARGET).arcsec
        assert offset < 0.25 and int(meta["FIBERID_LIST"]) == 48
        field_rows = g["PLUGMAP"].data
        idx = np.flatnonzero(field_rows["SDSS_ID"] == 112109926).item()
        assert int(field_rows["FIBERID_LIST"][idx]) == 48
        x = 10.0 ** h[1].data["LOGLAM"].astype(float)
        np.testing.assert_allclose(
            np.log10(x),
            g[0].header["COEFF0"] + g[0].header["COEFF1"] * np.arange(len(x)),
            atol=3e-7,
            rtol=0,
        )
        for col, n in [("FLUX", 0), ("IVAR", 1), ("OR_MASK", 3)]:
            np.testing.assert_array_equal(h[1].data[col], g[n].data[idx])
        epochs = clock(h[0].header)
        for j, row in enumerate(field_rows):
            data = (x, *(g[k].data[j].astype(float) for k in (0, 1, 3, 6)))
            if j == idx:
                target = data
                continue
            out = fixed(data, False)
            results.append(
                dict(
                    row=j,
                    fiber=str(row["FIBERID_LIST"]),
                    kind=str(row["OBJTYPE"]),
                    usable=out["usable"],
                    score=out.get("score"),
                    injections=inject(data, [day, j])
                    if out["usable"] and row["OBJTYPE"] == "science"
                    else None,
                    passed=out.get("passed", False),
                )
            )
    return target, dict(**epochs, offset_arcsec=offset, controls=results)


def sensitivity(spec):
    out = dict(
        nominal=fixed(spec),
        mask=fixed(spec, mask=True),
        sky=fixed(spec, cut_sky=True),
        narrower=fixed(spec, outer=3100),
        wider=fixed(spec, outer=4350),
        quadratic=fixed(spec, order=2),
    )
    wings = {}
    for line in ("Ha", "Hb"):
        z = window(spec, LINES[line])
        wings[line] = [
            dict(shift=m, peak=p, width=s, **measure(z, LINES[line], m, p, s))
            for m in (-300, -150, 0, 150, 300)
            for p, s in [(0, 100), (0, 300), (0, 550), (0, 900), (700, 280), (1050, 420)]
        ]
    out["hydrogen_grid"] = wings
    return out


def binned(spec, labelset):
    # Percent of each local continuum. Propagate the linear sideband covariance
    # within each bin. Retain the larger of counting and line-deletion errors.
    rows = []
    for label in labelset:
        w = window(spec, LINES[label])
        for center in range(-1800, 1801, 200):
            take = (w["v"] >= center - 100) & (w["v"] < center + 100)
            if not take.any():
                continue
            weights = w["w"][take]
            level = np.average(w["baseline"][take], weights=weights)
            value = np.average(w["f"][take], weights=weights)
            design = np.average(w["X"][take], axis=0, weights=weights)
            e2 = 1 / weights.sum() + (value / level) ** 2 * (design @ w["base_cov"] @ design)
            rows.append((label, center, 100 * (value / level - 1), 100 * np.sqrt(e2) / level))
    points = []
    for center in range(-1800, 1801, 200):
        sub = np.array([[v, e] for _, k, v, e in rows if k == center])
        assert len(sub) == len(labelset)
        value = np.mean(sub[:, 0])
        formal = np.linalg.norm(sub[:, 1]) / len(sub)
        jack = np.std(sub[:, 0], ddof=1) / np.sqrt(len(sub))
        points.append(dict(kms=center, pct=value, err=max(formal, jack)))
    return points


def fit_shape(windows, kind):
    """Non-negative line amplitudes. A shared kinematic shape, optional core."""
    phi = np.cos((np.arange(96) + 0.5) * np.pi / 96)

    def profiles(v, par):
        mu, speed, width, center, core = par
        if kind == "ring":
            emission = np.exp(-0.5 * ((v[:, None] - mu - speed * phi) / width) ** 2).mean(1)
        else:
            emission = profile(v, mu, speed, width)
        return np.array([emission, -np.exp(-0.5 * ((v - center) / core) ** 2)])

    def solve(x):
        par = np.array([0.0, 0.0, 300.0, 0.0, 180.0])
        par[free] = x
        values = []
        coef = []
        for w in windows:
            a = w["project"](profiles(w["v"], par)[:ncol]).T
            b, _ = nnls(a, w["y"])
            values.append(w["y"] - a @ b)
            coef.append(b)
        return np.concatenate(values), par, np.stack(coef)

    ncol = 2 if kind in ("single_core", "split_core", "ring") else 1
    free = [0]
    if kind in ("split", "split_core", "ring"):
        free.append(1)
    if kind != "narrow":
        free.append(2)
    if ncol == 2:
        free.extend((3, 4))
    lo = np.array([-450, 100, 80, -400, 70.0])
    hi = np.array([450, 1550, 1650, 400, 650.0])
    if kind == "ring":
        hi[2] = 650
    if kind in ("single", "narrow"):
        lo[0], hi[0] = -1500, 1500
    if kind == "narrow":
        # Fit an unresolved or nearly unresolved line as a contaminant.
        free.append(2)
        hi[2] = 125
    tried = []
    for vel, blur, mu in [
        (700, 280, 0),
        (900, 160, 0),
        (450, 650, 0),
        (700, 125, -750),
        (700, 125, 750),
    ]:
        x = np.array([mu, vel, blur, 0.0, 160.0])[free]
        result = least_squares(
            lambda z: solve(z)[0],
            np.clip(x, lo[free], hi[free]),
            bounds=(lo[free], hi[free]),
            x_scale="jac",
            max_nfev=250,
        )
        if result.success:
            tried.append(result)
    best = min(tried, key=lambda r: r.cost)
    resid, par, coef = solve(best.x)
    cov = np.linalg.pinv(best.jac.T @ best.jac)
    err = np.zeros(5)
    err[free] = np.sqrt(np.diag(cov)) * max(
        1, np.sqrt(resid @ resid / (len(resid) - len(windows) * (2 + ncol) - len(free)))
    )
    return dict(chi2=resid @ resid, par=par.tolist(), formal=err.tolist(), coef=coef.tolist())


def comparisons(specs):
    """All flexible shapes are exploratory. Transfer a whole fitted template to the other night."""
    a, b = [[window(s, LINES[k]) for k in PRIMARY] for s in specs]
    kinds = ("narrow", "single", "split", "single_core", "split_core", "ring")
    phi = np.cos((np.arange(96) + 0.5) * np.pi / 96)
    out = {}
    for k in kinds:
        row = {
            name: fit_shape(data, k) for name, data in [("train", a), ("test", b), ("both", a + b)]
        }
        fit = row["train"]
        mu, speed, width, center, core = fit["par"]

        def component(v, c):
            if k == "ring":
                m = np.exp(-0.5 * ((v[:, None] - mu - speed * phi) / width) ** 2).mean(1)
            else:
                m = profile(v, mu, speed, width)
            return c[0] * m - (c[-1] if len(c) == 2 else 0) * np.exp(
                -0.5 * ((v - center) / core) ** 2
            )

        gains = []
        grid = np.arange(-1900, 1901, 5)
        models = []
        for u, v, c in zip(a, b, fit["coef"], strict=True):
            signal = v["project"](component(v["v"], c) * v["level"] / u["level"])
            gains.append(float(signal @ (2 * v["y"] - signal)))
            models.append(100 * component(grid, c) / u["level"])
        row["transfer"] = gains
        row["mean_percent"] = np.mean(models, axis=0).tolist()
        out[k] = row
    out["kms"] = grid.tolist()
    return out


CAMERAS = {
    60558: (
        39334,
        "acbb9a836aecaf61d50028eaf94dc31e4f345a18b6a43316439cec33b5248b39",
        "c73992dddcb3366498cd20c3d6f0448a7d54ee91c5513aef7631702f382fbacf",
    ),
    60557: (
        39276,
        "4e44f4a4bfa913b833f743bccc06d8b0b205eb136e885b2cd84fe299e0ee0e1a",
        "4d9e76586d3070b908bad40b5bc18169c412bc9b670fef6eaf5c5d391d0920b1",
    ),
}


def arms(day):
    """Use native wavelength grids and require zero mask in an individual camera."""
    exp, red, blue = CAMERAS[day]
    out = {}
    for arm, digest in [("r", red), ("b", blue)]:
        f = fetch("fields/106XXX/106042/", f"spCFrame-{arm}2-{exp:08d}.fits", digest)
        with fits.open(f) as h:
            i = np.flatnonzero(h["PLUGMAP"].data["SDSS_ID"] == 112109926).item()
            assert h[0].header["MJD"] == day and i == 47
            spec = (
                10 ** h[3].data[i].astype(float),
                *(h[k].data[i].astype(float) for k in (0, 1, 2, 6)),
            )
            out[arm] = fixed(spec, mask=True)["lines"]
    sn = [out["b" if k in ("5876", "5016") else "r"][k]["sn"] for k in PRIMARY]
    out["score"] = sum(sn) / 2
    return out


def hydrogen(test):
    # Equivalent width is for the positive template, not the net signed area.
    # Max across continuum choices and the two nights is a stress envelope.
    result = {}
    for line in ("Ha", "Hb"):
        limits = {}
        for day in HASH:
            row = test[str(day)]
            limits[day] = max(
                (max(0, d["flux"]) + 3 * d["err"]) / d["cont"]
                for key in ("nominal", "narrower", "wider", "quadratic", "sky")
                for d in [row[key]["lines"][line]]
            )
        grid = [test[str(day)]["hydrogen_grid"][line] for day in HASH]
        combined = [(a["sn"] + b["sn"]) / np.sqrt(2) for a, b in zip(*grid, strict=True)]
        result[line] = dict(limits_A=limits, max_joint_sn=max(combined))
    return result


def interpretation(kinds):
    # Point predictions on the reserved night, conditional on the four chosen
    # helium lines. Excludes the period, the eclipse data and the training score.
    from scipy.special import softmax

    labels = ["no_lines", "narrow", "single", "split", "single_core", "split_core", "ring"]
    score = np.array([0.0] + [sum(kinds[k]["transfer"]) for k in labels[1:]])
    result = {}
    for name, prior, noise in [
        ("equal", np.ones(7), 1.0),
        ("skeptical", [0.25, 0.1, 0.1, 0.01, 0.52, 0.01, 0.01], 1.5),
    ]:
        result[name] = dict(
            zip(labels, softmax(np.log(prior) + score / (2 * noise**2)), strict=True)
        )
    periods = json.loads((CACHE / "forecast.json").read_text())["period"]
    radii = []
    for m, n in [(0.55, 0.013), (0.80, 0.025), (1.0, 0.045)]:
        q = m / n
        a = (1.3271244e11 * (m + n) * (periods / (2 * np.pi)) ** 2) ** (1 / 3)
        rl = a * 0.49 * q ** (2 / 3) / (0.60 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
        gm = 1.3271244e11 * m * np.sin(np.deg2rad(85)) ** 2
        radii.append(
            dict(
                m=m,
                n=n,
                a_km=a,
                roche_km=rl,
                speed_at_90pct_kms=np.sqrt(gm / (0.90 * rl)),
                radius_km={k: gm / kinds[k]["both"]["par"][1] ** 2 for k in ["ring", "split_core"]},
            )
        )
    result["examples"] = radii
    return result


def main():
    result = {}
    spectra = []
    for day in HASH:
        spec, report = field(day)
        spectra.append(spec)
        report.update(sensitivity(spec))
        report["line_areas"] = direct(spec)
        report["arms"] = arms(day)
        report["helium"] = binned(spec, PRIMARY)
        report["hydrogen"] = binned(spec, ("Ha", "Hb"))
        ref = report["nominal"]
        print(day, report["start_utc"], report["phase"], ref["score"], ref["count"])
        print(
            "controls",
            sum(a["usable"] for a in report["controls"]),
            sum(a["passed"] for a in report["controls"]),
        )
        result[str(day)] = report
    result["shapes"] = comparisons(spectra)
    for k, v in result["shapes"].items():
        if k == "kms":
            continue
        print(
            k,
            round(v["both"]["chi2"], 1),
            np.round(v["both"]["par"], 2),
            np.round(v["both"]["formal"], 2),
            round(sum(v["transfer"]), 2),
        )
    result["balmer"] = hydrogen(result)
    result["models"] = interpretation(result["shapes"])
    (OUT / "spectrum.json").write_text(json.dumps(result, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
