"""Astrophysical scales, image motion and a search for another light cycle."""

import json

import numpy as np
import pandas as pd
from archive import J, ground, neighbours
from astropy.constants import G, M_sun, R_sun, au, c
from astropy.timeseries import LombScargle
from clock import MID, SPAN, F, lock
from profiles import Fit, observations
from scipy.optimize import minimize_scalar

YEAR = 365.25 * 86400
MU = G.value * M_sun.value
C = c.value


def physical(m1, m2, rate, period):
    """Circular, conservative, no spin losses. Positive m is donor loss."""
    a = (MU * (m1 + m2) * (period / (2 * np.pi)) ** 2) ** (1 / 3)
    q = m2 / m1
    r = 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
    chirp = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2
    gr = -(192 * np.pi / 5) * (2 * np.pi * MU * chirp / (period * C**3)) ** (5 / 3)
    m = (rate - gr) * m2 * YEAR / (3 * period * (1 - q))
    # Approximate Roche radius proportional to a*(M2/Mtotal)^(1/3).
    # Steady contact requires (xi - 1/3) d ln M2 = (2/3) d ln P.
    xi = -1 / 3
    contact = gr * (xi - 1 / 3) / (xi - 1 / 3 + 2 * (1 - q))
    implied = 1 / 3 - 2 * rate * m2 * YEAR / (3 * period * m)
    return dict(
        m1=m1,
        m2=m2,
        separation_km=a / 1000,
        donor_rsun=r * a / R_sun.value,
        donor_density=3 * m2 * M_sun.value / (4 * np.pi * (r * a) ** 3) / 1000,
        k_edge_kms=2 * np.pi * a / period * q / (1 + q) / 1000,
        gw_only=gr * 1e12,
        required_mdot=m,
        steady_rate=contact * 1e12,
        required_exponent=implied,
    )


def scales(root=J):
    shared = pd.read_csv(root / "profiles.csv").set_index("name").loc["shared"]
    rate = shared.rate * 1e-12
    prop = [
        physical(a, b, rate, shared.period)
        for a, b in [(0.8, 0.05), (0.6, 0.03), (1.0, 0.12)]
    ]
    acc = C * rate / shared.period
    m3 = 0.3
    r = np.sqrt(m3 * MU / acc)
    orbit = 2 * np.pi * np.sqrt(r**3 / (MU * (m3 + 0.85)))
    dt = 7.7 * YEAR
    x = 2 * np.pi * dt / orbit
    delay = (1 - np.cos(x)) * r * m3 / (m3 + 0.85) / C
    return dict(
        mass_examples=prop,
        apparent_acceleration=acc,
        third_mass=m3,
        outer_au=r / au.value,
        outer_years=orbit / YEAR,
        quadratic_delay=acc * dt**2 / (2 * C),
        light_travel_delay=delay,
        timescale_myr=shared.period / (rate * YEAR * 1e6),
        milliseconds_per_year=rate * 1000 * YEAR,
        wave_mHz=2000 / shared.period,
    )


def trough(model):
    a, b = np.split(np.asarray(model["coef"]), 2)
    h = np.arange(1, len(a) + 1)

    def series(u):
        return np.real(np.sum((a - 1j * b) * np.exp(2j * np.pi * u * h)))

    z = minimize_scalar(series, method="bounded", bounds=(-0.4, -0.15))
    t = z.x / (F + model["df"] / SPAN)
    return t * 86400


def localization():
    d = ground()
    d = d[d.clean].copy()
    data = observations()
    fit = Fit(data[data.band < 3])
    z = lock()["clean_quadratic"]
    t = d.time.to_numpy()
    phi = (t - MID) * F + z["df"] * fit.x + z["q"] * fit.x**2
    c1, c2 = np.split(np.asarray(z["coef"]), 2)
    h = np.arange(1, 5)
    pred = np.real(np.exp(2j * np.pi * phi[:, None] * h) @ (c1 - 1j * c2))
    dy = fit.subtract(pred)
    yr = np.floor((t + 150) / 365.25)
    w = fit.w**2

    def measure(v):
        dv = fit.subtract(v)

        def estimate(u):
            return np.sum((dy * dv * w)[u]) / np.sum((dy**2 * w)[u])

        vals = np.array([estimate(yr != k) for k in np.unique(yr)])
        return [estimate(yr == yr), np.std(vals) * np.sqrt(len(vals) - 1)]

    field = neighbours().iloc[1]
    return dict(
        east=measure(d.east.to_numpy()),
        north=measure(d.north.to_numpy()),
        neighbour_arcsec=field.sep,
        neighbour_G=field.phot_g_mean_mag,
        flux_ratio=10 ** (0.4 * (19.291464 - field.phot_g_mean_mag)),
    )


def residual_search():
    # Look for a nearby photometric orbital or disc frequency. No candidate
    # selection from this search. Preserve the observing window in each null.
    d = observations()
    d = d[d.band < 3]
    obj = Fit(d, "separate")
    p = obj.solve("quadratic")
    _, _, resid, _, _ = obj.model(p.x, "quadratic", True)
    t = obj.dt
    y = resid / obj.w
    i = np.unique(np.floor(d.time - 0.8), return_inverse=True)[1]
    df = 1 / (5 * np.ptp(t))
    grid = np.arange(0.92 * F, 1.08 * F, df)
    ok = abs(grid - F) > 0.002 * F
    start = grid[0]

    def peak(v):
        ls = LombScargle(t, v, dy=1 / obj.w)
        s = ls.power(grid, method="fast", assume_regular_frequency=True, normalization="psd")
        j = np.argmax(np.where(ok, s, -np.inf))
        return s[j], grid[j]

    score, freq = peak(y)
    rng = np.random.default_rng(28560)
    draws = np.array(
        [
            peak(obj.subtract(y * rng.choice([-1.0, 1.0], size=i.max() + 1)[i]))[0]
            for _ in range(256)
        ]
    )
    threshold = np.quantile(draws, 0.99, method="higher")
    # Power near the truth must exceed the threshold for a scan over the
    # entire range. Does not require beating an alias elsewhere in the scan.
    hits = {}
    for amplitude in (0.005, 0.010, 0.015, 0.020, 0.030):
        count = 0
        for _ in range(256):
            f = rng.choice(grid[ok]) + rng.uniform(-0.5, 0.5) * df
            signal = amplitude * np.sin(2 * np.pi * (t * f + rng.random()))
            raw = y + obj.subtract(signal)
            k = round((f - start) / df)
            power = LombScargle(t, raw, dy=1 / obj.w).power(
                grid[k], method="cython", normalization="psd"
            )
            count += int(power > threshold)
        hits[str(amplitude)] = count
    return dict(
        peak_frequency=freq,
        peak_minutes=1440 / freq,
        power=score,
        exceed=int(sum(draws >= score)),
        draws=len(draws),
        threshold=threshold,
        recovered=hits,
    )


def run():
    m = lock()
    z = m["clean_quadratic"]
    z0 = trough(z)
    error = np.std(list(map(trough, z["jack"]))) * np.sqrt(len(z["jack"]) - 1)
    out = dict(
        **scales(),
        bjd=2459000.5 + MID + z0 / 86400,
        zero_s=z0,
        zero_year_error_s=error,
        green_s=trough(m["g_quadratic"]),
        red_s=trough(m["r_quadratic"]),
        position=localization(),
        search=residual_search(),
    )
    raw = json.dumps(out, indent=2, allow_nan=False)
    (J / "physical.json").write_text(raw + "\n")
    print(raw)


if __name__ == "__main__":
    run()
