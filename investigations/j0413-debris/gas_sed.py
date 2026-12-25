"""Compare WD photospheres, a dwarf companion and a warm continuum."""

from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.io.votable import parse_single_table
from gas_spx import ARC, DEC, POS, RA, P
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares
from scipy.special import expit, logsumexp


def phot():
    def select(name, key, expected):
        # Read IDs as strings. A mixed-type pandas row can round a 64-bit ID.
        rows = pd.read_csv(P / (name + ".csv"), dtype={key: str})
        matches = rows[rows[key] == expected]
        assert len(matches) == 1, f"missing or duplicate {name} counterpart"
        return matches.iloc[0]

    ps = select("ps1", "objID", "116820633605753453")
    gaia = select("gdr3", "source_id", "3297624010960666624")
    k = select("gcs", "sourceid", "442399812861")
    assert int(k.framesetid) == 442381638589
    pm = np.array([gaia.pmra, gaia.pmdec]) / 1000
    for pos, dt in [
        ([ps.raMean, ps.decMean], (ps.epochMean - 57388.5) / 365.25),
        ([k.ra, k.dec], k.epoch - 2016.0),
    ]:
        assert np.linalg.norm((pos - POS) * ARC - pm * dt) < 0.5, "counterpart off Gaia track"
    allwise = pd.read_csv(P / "allwise.csv")
    b = allwise.iloc[np.argmin(np.hypot(allwise.ra - RA, allwise.dec - DEC))]
    mag = np.r_[
        [ps[c + "MeanPSFMag"] for c in "grizy"],
        [gaia["phot_" + c + "_mean_mag"] for c in ["g", "bp", "rp"]],
        k.kapermag3,
        b.w1mpro,
        b.w2mpro,
    ]
    err = np.r_[
        [ps[c + "MeanPSFMagErr"] for c in "grizy"],
        [0.01] * 3,
        k.kapermag3err,
        b.w1sigmpro,
        b.w2sigmpro,
    ]
    return mag, err


def wd(kind):
    t = np.loadtxt(P / ("Table_" + kind), skiprows=2)
    grav = np.unique(t[:, 1])
    temp = np.unique(t[:, 0])
    grid = t.reshape(len(grav), len(temp), -1)
    assert np.all(grid[:, :, 0] == temp[None, :])
    return RegularGridInterpolator(
        (grav, temp), grid[:, :, [2, 30, 31, 32, 33, 34, 38, 39, 40, 16, 17, 18]]
    )


ext = np.array([3.61, 2.59, 1.91, 1.50, 1.25, 2.76, 3.29, 2.02, 0.35, 0.19, 0.15])


def fit(kind, tfix=None, par=4.7544, sigma=0.1776):
    model = wd(kind)
    mag, err = phot()

    def predict(x):
        g, t, p, e = x
        return model([[g, t if tfix is None else tfix]])[0, 1:] + 10 - 5 * np.log10(p) + ext * e

    def res(x):
        return np.r_[((mag - predict(x)) / np.hypot(err, 0.045))[:8], (x[2] - par) / sigma]

    q = least_squares(
        res,
        [8.0, 16000, 4.7544, 0.1],
        bounds=([7.0, 8500, 3.6, 0.0], [9.0, 35000, 6.0, 0.24]),
        x_scale="jac",
    )
    g, t, p, e = q.x
    if tfix is not None:
        q.x[1] = tfix
    return q.x, q.fun @ q.fun, model([[g, t if tfix is None else tfix]])[0, 0], predict(q.x)


KWW = np.array([632.5623, 309.54, 171.787]) * 1e6
RS = 6.957e8
PC = 3.08567758e16


def flux(mag):
    return KWW * 10 ** (-0.4 * mag)


@lru_cache
def band(name):
    table = parse_single_table(P / (name + ".xml"))
    params = {k.name: k.value for k in table.params}
    wl = table.array["Wavelength"].astype(float).data
    weight = (
        table.array["Transmission"].astype(float).data
        * np.gradient(wl)
        * wl ** int(params["DetectorType"])
    )
    with fits.open(P / "alpha_lyr_stis_011.fits") as h:
        ref = np.interp(wl, h[1].data["WAVELENGTH"], h[1].data["FLUX"])
    # Vega calibrated band integral. Input Planck fluxes below are microJy.
    scale = (
        weight / (weight @ ref) * float(params["ZeroPoint"]) * 1e6 * 2.99792458e18 / wl**2 * 1e-29
    )
    return wl / 1e4, scale


def blackbody(t, r, d, wl):
    nu = 299792458.0 / (wl * 1e-6)
    return (
        np.pi
        * 2
        * 6.62607015e-34
        * nu**3
        / 299792458.0**2
        / np.expm1(4.79924307e-11 * nu / t)
        * (RS * r / d / PC) ** 2
        * 1e32
    )


def bands(temps, d):
    y = []
    for k in ["K", "W1", "W2"]:
        wl, w = band(k)
        y.append(blackbody(temps[:, None], 1.0, d, wl) @ w)
    return np.stack(y, axis=1)


def field_dwarfs():
    seq = {}
    for line in (P / "dwarfs.txt").read_text().splitlines():
        v = line.split()
        if len(v) < 25 or not v[0].endswith("V") or v[0][0] not in "MLTY" or "." in v[0]:
            continue
        try:
            k, c1, c2 = map(float, v[22:25])
            seq[v[0]] = np.array([k, k - c1, k - c1 - c2])
        except ValueError:
            continue
    return seq


def quant(v, w):
    i = np.argsort(v)
    return np.interp([0.05, 0.5, 0.95], np.cumsum(w[i]) / w.sum(), v[i])


def wd_spectrum(kind, x, wl):
    g, t, p, e = x
    table = np.loadtxt(P / ("Table_" + kind), skiprows=2)
    grav = np.unique(table[:, 1])
    temp = np.unique(table[:, 0])
    # Approximate the smooth continuum using the Montreal i,z,y,J,H,K,W1,W2 anchors.
    grid = table.reshape(len(grav), len(temp), -1)[:, :, [32, 33, 34, 14, 15, 16, 17, 18]]
    mag = (
        RegularGridInterpolator((grav, temp), grid)([[g, t]])[0]
        + 10
        - 5 * np.log10(p)
        + e * np.r_[ext[2:5], 0.89, 0.56, ext[-3:]]
    )
    val = np.r_[[3631e6] * 3, 1530e6, 1019e6, KWW] * 10 ** (-0.4 * mag)
    wave = np.array([0.755, 0.87, 0.962, 1.25, 1.635, 2.201, 3.353, 4.603])
    val = np.r_[val, val[-1] * (4.603 / 5.2) ** 1.9]
    return np.exp(np.interp(np.log(wl), np.log(np.r_[wave, 5.2]), np.log(val)))


def evaluate(kind, tfix=None, floor=0.10, **kwargs):
    x, chi, m, pred = fit(kind, tfix, **kwargs)
    g, t, p, e = x
    d = 1000 / p
    r = np.sqrt(1.3271244e20 * m / (10**g * 0.01)) / RS
    mag, err = phot()
    star = flux(pred[-3:])
    obs = flux(mag[-3:])
    y = obs - star
    # Instrument, stellar model and non-simultaneity floor, plus photometric errors.
    sigma = np.hypot(obs * np.hypot(0.4 * np.log(10) * err[-3:], floor), 0.07 * star)
    att = 10 ** (-0.4 * ext[-3:] * e)
    temp = np.geomspace(500, 2500, 201)
    rad = np.geomspace(0.03, 1.5, 221)
    models = bands(temp, d)[:, None, :] * att * rad[None, :, None] ** 2
    chi2 = np.sum(((y - models) / sigma) ** 2, axis=-1)
    l = -0.5 * chi2
    wt = np.exp(l - logsumexp(l))
    i, j = np.unravel_index(np.argmin(chi2), chi2.shape)
    lum = (rad[None, :] / r) ** 2 * (temp[:, None] / t) ** 4
    dust = dict(
        logz=logsumexp(l) - np.log(l.size),
        t=quant(temp, wt.sum(axis=1)),
        r=quant(rad, wt.sum(axis=0)),
        fraction=quant(lum.ravel(), wt.ravel()),
        best=[temp[i], rad[j]],
        chi2=chi2[i, j],
        model=models[i, j],
        flat_ring_Rsun=r * (2 / (3 * np.pi)) ** (1 / 3) * (t / temp[i]) ** (4 / 3),
        isolated_grain_Rsun=0.5 * r * (t / temp[i]) ** 2,
    )
    seq = field_dwarfs()
    # Equal weight per integer subtype, scatter in luminosity (including distance)
    # and both colours, integrated with a fixed Gauss-Hermite product rule.
    u, w = np.polynomial.hermite.hermgauss(29)
    J = np.stack(np.meshgrid(u, u, u, indexing="ij"), axis=-1).reshape(-1, 3)
    prob = np.einsum("i,j,k->ijk", w, w, w).ravel() / np.pi**1.5
    dm = np.sqrt(2) * (J @ np.array([[0.36, 0.36, 0.36], [0.16, 0, 0], [0, 0, 0.16]]))
    ln = []
    for label, ab in seq.items():
        base = ab + 5 * np.log10(d / 10) + e * ext[-3:]
        scores = -0.5 * np.sum(((y - flux(base + dm)) / sigma) ** 2, axis=1)
        ln.append(logsumexp(scores, b=prob))
    best = list(seq)[np.argmax(ln)]
    alt = dict(
        logz=logsumexp(ln) - np.log(len(ln)),
        best=best,
        model=flux(seq[best] + 5 * np.log10(d / 10) + e * ext[-3:]),
        per_type=dict(zip(seq, ln)),
    )
    alt["template_chi2"] = np.sum(((y - alt["model"]) / sigma) ** 2)
    gap = dust["logz"] - alt["logz"]
    return dict(
        kind=kind,
        fixed=tfix,
        x=x,
        mass=m,
        Rsun=r,
        chi_optical=chi,
        pred_mag=pred,
        star=star,
        observed=obs,
        excess=y,
        error=sigma,
        abs_excess=-2.5 * np.log10(y / KWW) - 5 * np.log10(d / 10) - e * ext[-3:],
        dust=dust,
        dwarf=alt,
        gap=gap,
        conditional_weight=expit(gap + np.log([1.0, 1 / 99])),
    )


def grid():
    return [
        evaluate(k, t, f)
        for f in [0.10, 0.20]
        for k, t in [("DB", None), ("DB", 12370), ("DA", None), ("DA", 19510)]
    ]


def predictive(s, star, floor):
    """Marginalize the older-data temperature/area ridge before looking at SPHEREx."""
    _, _, p, ebv = star["x"]
    temp = np.geomspace(500, 2500, 201)
    rad = np.geomspace(0.03, 1.5, 221)
    prior = (
        bands(temp, 1000 / p)[:, None, :] * 10 ** (-0.4 * ext[-3:] * ebv) * rad[None, :, None] ** 2
    )
    chi = np.sum(((prior - star["excess"]) / star["error"]) ** 2, axis=-1)
    weight = np.exp(-chi / 2 - logsumexp(-chi / 2)).ravel()
    w = np.array([v["wl"] for v in s["bins"]])
    sp = wd_spectrum(star["kind"], star["x"], w)
    trans = 10 ** (
        -0.4
        * ebv
        * np.interp(w, [0.8, 1.25, 1.65, 2.2, 3.35, 4.6], [1.86, 0.89, 0.56, 0.35, 0.19, 0.15])
    )
    grid = blackbody(temp[:, None], 1, 1000 / p, w) * trans
    grid = (grid[:, None, :] * rad[None, :, None] ** 2).reshape(-1, len(w))
    mean = weight @ grid
    delta = grid - mean
    template = (delta.T * weight) @ delta
    observed = np.array([v["mean"] for v in s["bins"]])
    noise = np.array([v["noise"] for v in s["bins"]])
    sys = np.array([v["scale"] for v in s["bins"]])
    data_cov = np.diag(noise**2) + np.outer(sys, sys) + 0.07**2 * np.outer(sp, sp)
    red = w > 2.45
    cov = data_cov + template
    W = np.linalg.inv(cov[red][:, red])
    # Local linearization of the scale error. Also report the full posterior
    # predictive mixture over old-data templates, including measurement noise.
    a = mean[red]
    y = (observed - sp)[red]
    amp = (a @ W @ y) / (a @ W @ a)
    W0 = np.linalg.inv(data_cov[red][:, red])
    A = grid[:, red]
    prec = np.einsum("ij,ij->i", A @ W0, A)
    pred = A @ W0 @ y / prec
    from scipy.optimize import brentq
    from scipy.special import ndtr

    def prob(x):
        return weight @ ndtr((x - pred) * np.sqrt(prec))

    quantiles = [brentq(lambda x: prob(x) - pr, -5, 15) for pr in [0.025, 0.16, 0.5, 0.84, 0.975]]
    return dict(
        floor=floor,
        mean=mean,
        template_cov=template,
        star=sp,
        measurement_cov=data_cov,
        amp=amp,
        width=(a @ W @ a) ** -0.5,
        chi_prediction=(y - a) @ W @ (y - a),
        scale_quantiles=quantiles,
    )


def geometry(s, star, annulus, forecast):
    # Joint fit only for interpretation. The independent forecast above never
    # uses SPHEREx to select a temperature, gravity, extinction or inclination.
    from scipy.linalg import block_diag

    _, temp, p, ebv = star["x"]
    radius = star["Rsun"]
    w = np.array([b["wl"] for b in s["bins"]])
    red = w > 2.45
    y = np.r_[star["excess"], (np.array([b["mean"] for b in s["bins"]]) - forecast["star"])[red]]
    V = block_diag(np.diag(star["error"] ** 2), forecast["measurement_cov"][red][:, red])
    W = np.linalg.inv(V)
    x = np.geomspace(0.035, 1.0, 1000)
    law = temp * (2 / (3 * np.pi)) ** 0.25 * (radius / x) ** 0.75
    trans = 10 ** (-0.4 * ebv * np.interp(w[red], [2.2, 3.35, 4.6], [0.35, 0.19, 0.15]))

    def spectrum(T):
        return np.column_stack(
            [
                bands(T, 1000 / p) * 10 ** (-0.4 * ext[-3:] * ebv),
                blackbody(T[:, None], 1, 1000 / p, w[red]) * trans,
            ]
        )

    b = spectrum(law)
    pred = np.cumsum(((b[1:] + b[:-1]) * 0.5 * np.diff(x * x)[:, None])[::-1], axis=0)[::-1]

    def score(grid):
        return np.einsum("ij,ij->i", (grid - y) @ W, grid - y)

    temps = np.geomspace(500, 2500, 401)
    free = spectrum(temps)
    area = free @ W @ y / np.einsum("ij,ij->i", free @ W, free)
    chi = score(free * area[:, None])
    i = np.argmin(chi)
    rows = []
    for deg in range(0, 91, 5):
        flux = pred * np.cos(np.deg2rad(deg))
        val = score(flux)
        keep = np.flatnonzero(law[:-1] <= 1800)
        k = keep[val[keep].argmin()]
        factor = 1.3271244e11 * star["mass"] / 695700 * np.sin(np.deg2rad(deg)) ** 2
        rin, rout = [factor / annulus[name][2] ** 2 for name in ["inner", "outer"]]
        rows.append(
            dict(
                deg=deg,
                chi2=val[k],
                dust_in=x[k],
                T_in=law[k],
                gas_in=rin,
                gas_out=rout,
                gas_clear=rin > radius,
                overlap=bool(rin > radius and rout > x[k] and rin < 1),
            )
        )
    return dict(
        limits=tilt(star, annulus, rows[6]["dust_in"]),
        flux=y,
        cov=V,
        free=dict(chi2=chi[i], T=temps[i], R=np.sqrt(area[i])),
        passive=rows,
    )


def review(s, annulus, meta):
    out = []
    for floor in [0.10, 0.20]:
        for kind, T in [("DB", None), ("DB", 12370), ("DA", None), ("DA", 19510)]:
            # Keep DR3 passbands. Replace, rather than multiply, the parallax likelihood.
            star = evaluate(
                kind,
                T,
                floor,
                par=meta["parallax"],
                sigma=np.hypot(meta["parallax_error"], meta["tentative_parallax_bias"]),
            )
            f = predictive(s, star, floor)
            out.append(dict(solution=star, prediction=f, geometry=geometry(s, star, annulus, f)))
    return out


def methane(table, star):
    # Retrospective shape-only test, no distance/radius penalty for the T dwarf.
    from gas_spx import group
    from source import F

    spectrum = np.loadtxt(F / "atmo1100.txt")
    lam = spectrum[:, 0] / 1e4
    fnu = spectrum[:, 1] * lam**2
    assert np.all(np.diff(lam) > 0) and lam[0] < 2.8 and lam[-1] > 4
    use = table.query("status=='ok' and nref>0 and 3.0<=wl<3.68").copy()
    g, t, p, e = star["x"]
    w = use.wl.to_numpy()
    stellar = wd_spectrum(star["kind"], star["x"], w)
    trans = 10 ** (-0.4 * e * np.interp(w, [2.2, 3.35, 4.6], [0.35, 0.19, 0.15]))
    dust = blackbody(*star["dust"]["best"], 1000 / p, w) * trans
    # Approximate filter response by a Gaussian at the delivered width.
    R = np.exp(
        -0.5 * ((lam[None, :] - w[:, None]) / (use.bw.to_numpy()[:, None] / 2.355)) ** 2
    ) * np.gradient(lam)
    dwarf = ((R @ fnu) / R.sum(1)) * trans
    use["bin_id"] = np.searchsorted([3.21, 3.4], w)
    use["wd"], use["thermal"], use["atmo"] = stellar, dust, dwarf
    groups = []
    for _, b in use.groupby("bin_id"):
        d = group(b)
        for key in ["wd", "thermal", "atmo"]:
            d[key] = np.average(b[key], weights=b.error**-2)
        d["npass"] = b.season.nunique()
        groups.append(d)

    def vec(key):
        return np.array([d[key] for d in groups])

    y = vec("mean") - vec("wd")
    V = (
        np.diag(vec("noise") ** 2)
        + np.outer(vec("scale"), vec("scale"))
        + 0.07**2 * np.outer(vec("wd"), vec("wd"))
    )
    W = np.linalg.inv(V)
    l, c, r = vec("wl")
    contrast = np.array([(r - c) / (r - l), -1, (c - l) / (r - l)])

    def shape(k):
        a = vec(k)
        scale = max(0.0, (a @ W @ y) / (a @ W @ a))
        return dict(
            fit=scale * a,
            chi2=(y - scale * a) @ W @ (y - scale * a),
            depression=contrast @ (scale * a),
        )

    return dict(
        groups=groups,
        cov=V,
        excess=y,
        contrast=contrast @ y,
        error=np.sqrt(contrast @ V @ contrast),
        thermal=shape("thermal"),
        dwarf=shape("atmo"),
    )


def atmosphere_null(data):
    """Put emission-free H/He spectra on the actual BOSS pixel/variance grid."""
    import tarfile

    from gas_measure import CA, measures, region
    from source import F

    w, y, iv, mask = data
    area = (w > 8320) & (w < 8850) & (iv > 0)
    side = area & (np.abs(w[:, None] - CA).min(1) > 23)
    output = []
    with tarfile.open(F / "he-grid_v3.tar") as tar:
        for code in ["300", "050", "020"]:
            path = f"models/800_{code}_ML125"
            series = tar.extractfile(path).read().decode("ascii").split("Effective temperature")
            grid = np.fromstring(series[0], sep=" ")
            air = grid[1:]
            assert len(air) == grid[0] == 2711
            # Air to vacuum via the optical refractive index near 855 nm.
            vac = air * 1.0002747
            for T in [12000, 13000, 14000]:
                (row,) = [r for r in series[1:] if float(r.split()[1]) == T]
                header, body = row.split("\n", 1)
                fnu = np.fromstring(body, sep=" ")
                assert len(fnu) == len(air) and float(header.split()[4]) == 1e8
                # The atmosphere samples are too coarse for narrow-line tests.
                model = np.interp(w, vac, fnu / vac**2)
                model *= np.median(y[side] / model[side])

                def check(strict):
                    r = region((w, model, iv, mask), strict=strict)
                    q = measures(r)
                    return dict(area=q["total"], z=q["z"], members=q["members"])

                output.append(
                    dict(
                        T=T,
                        He_H=float(header.split()[-1]),
                        file=path,
                        samples=int(sum((vac > 8400) & (vac < 8770))),
                        normal=check(False),
                        strict=check(True),
                    )
                )
    return output


def tilt(star, annulus, rin):
    # Solve GM sin^2(i)/v_projected^2 = R, for the median speed and its
    # marginal 16th/84th percentiles. These are conditional geometric limits.
    def threshold(which, R):
        speeds = np.array(annulus[which][1:4])
        return np.rad2deg(np.arcsin(speeds * np.sqrt(R * 695700 / (1.3271244e11 * star["mass"]))))

    return dict(
        dust_inner=rin,
        clear_deg=threshold("inner", star["Rsun"]),
        reach_deg=threshold("outer", rin),
        mass=star["mass"],
        radius=star["Rsun"],
    )
