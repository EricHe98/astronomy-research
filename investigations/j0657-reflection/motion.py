"""Joint velocity checks. Sign convention: receding positive, phase zero minimum light."""

import json
from types import SimpleNamespace

import numpy as np
from archive65 import (
    APO,
    PER,
    POS,
    SID,
    C,
    S,
    Z,
    bjd,
    center,
    fit,
    measure,
    phase,
    read,
    sha,
)
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr, logsumexp


def sky_data(f):
    sky = {}
    with fits.open(f) as h:
        info = h[2].data[0]
        assert (
            info["GAIA_ID"] == SID
            and np.hypot(info["RACAT"] - POS.ra.deg, info["DECCAT"] - POS.dec.deg) * 3600 < 0.2
        )
        for e in h[5:]:
            w = 10.0 ** e.data["loglam"].astype(float)
            a = e.data["sky"].astype(float)
            v = C * np.log(w / 6302.046)
            ix = abs(v) < 380
            y = np.maximum(a[ix] - np.median(a[(abs(v) > 400) & (abs(v) < 900)]), 0.0)
            centroid = np.sum(y * v[ix]) / np.sum(y) - e.header["HELIO_RV"]
            sky[e.header["EXPOSURE"]] = (C * np.log(w / 6564.614), a, centroid)
    return sky


def sample():
    rows = []
    for day in (59273, 59274, 59275, 59293):
        f = S / f"spec-015282-{day}-4478236038.fits"
        sky = sky_data(f)
        seq = read(f, SimpleNamespace(sdss_id=74637484, CATALOGID=4478236038, MJD=day, FIELD=15282))
        t = bjd(np.array([x[0] for x in seq]) / 86400, APO, POS, "tai")
        for (start, exptime, num, lines), z, t0 in zip(seq, measure(seq), t):
            rows.append(
                dict(
                    day=day,
                    exp=num,
                    s=exptime,
                    t=t0,
                    phase=phase(t0),
                    raw=z["v"] if z["good"] else None,
                    keep=bool(z["good"]),
                    lines=lines,
                    sky=sky[num][:2],
                    oi=sky[num][2],
                    sha=sha(f),
                )
            )
    assert len(rows) == 11 and sum(x["keep"] for x in rows) == 10
    return rows


def absorb(rows):
    good = np.array([r["keep"] for r in rows])
    dat = [r["lines"] for r in rows]
    t = np.array([r["t"] for r in rows])
    s = np.array([r["s"] for r in rows]) / 60
    days = np.array([r["day"] for r in rows])
    out = {}
    for cut in [0, 400, 650, 900, 1200]:
        trimmed = []
        for lines in dat:
            trimmed.append([None] + [tuple(u[abs(d[0]) > cut] for u in d) for d in lines[1:]])
        curves, width = fit(trimmed)
        est = [center(g.sum(0)) for g in curves]
        v, e = np.array(est).T
        key = str(cut)
        sub = dict(
            widths=width,
            points=[dict(v=x, e=y) if np.isfinite(x + y) else None for x, y in est],
            fits={},
        )
        for fold in (1, 2, 0.5):
            ph = (t - 59276) * 1440 / (PER * fold) - 0.335 / fold
            a = np.sinc(s / (PER * fold))
            for free in [True, False] if fold == 1 else [True]:
                X = np.stack(
                    [np.ones(len(t)), -a * np.sin(ph * 2 * np.pi), a * np.cos(ph * 2 * np.pi)], 1
                )
                if not free:
                    X = X[:, :2]
                for floor in (15, 35):
                    ix = good & np.isfinite(v + e)
                    cov = (
                        np.diag(e**2 + floor**2)
                        + ((days[:, None] == days) * float(floor == 35)) * 25**2
                    )

                    def solve(ix):
                        u = X[ix]
                        W = np.linalg.inv(cov[ix, :][:, ix])
                        V = np.linalg.inv(u.T @ W @ u)
                        b = V @ u.T @ W @ v[ix]
                        res = v[ix] - u @ b
                        return dict(
                            b=b.tolist(),
                            sd=np.sqrt(np.diag(V)).tolist(),
                            chi2=res @ W @ res,
                            n=int(ix.sum()),
                        )

                    st = solve(ix)
                    if fold == 1 and not free:
                        st["omit_night"] = {
                            str(d): solve(ix & (days != d)) for d in np.unique(days)
                        }
                        W = np.linalg.inv(cov[ix, :][:, ix])
                        resid = v[ix] - np.sum(W @ v[ix]) / W.sum()
                        st["constant"] = float(resid @ W @ resid)
                    sub["fits"][f"{fold}_{'free' if free else 'locked'}_{floor}"] = st
        out[key] = sub
    return out


def emission(rows, line=0, spacing=5.0, scale=1.0, order=2, sky=False, ref=250.0):
    # Pixel likelihood conditional on the broadband phase. Integrate a nonnegative line amplitude.
    # Arbitrary continuum shared by all hypotheses within each exposure.
    grid = np.arange(-950.0, 951.0, 2.5)
    widths = (65.0, 90.0, 125.0, 165.0)
    curves = []
    summary = []
    for r in rows:
        v, f, w = r["lines"][line]
        ix = abs(v) < 1500
        v, f, w = v[ix], f[ix], w[ix] / scale**2
        X = np.vander(v / 1500, N=order + 1)
        if sky:
            X = np.column_stack([X, np.interp(v, *r["sky"])])
        Q = np.linalg.qr(X * np.sqrt(w)[:, None])[0]
        y = f * np.sqrt(w)
        y -= Q @ (Q.T @ y)
        ll = []
        for width in widths:
            # Nine substeps average sinusoidal motion for a reference K=250 km/s.
            offset = np.arange(-4, 5) / 9 * r["s"] / 60 / PER
            smear = ref * (
                np.sin((r["phase"] + offset) * 2 * np.pi) - np.sin(r["phase"] * 2 * np.pi)
            )
            G = np.mean(
                np.exp(-0.5 * ((v[None, :, None] - grid[:, None, None] - smear) / width) ** 2),
                axis=2,
            ) * np.sqrt(w)
            G -= (G @ Q) @ Q.T
            norm = np.sum(G**2, axis=1)
            dot = G @ y
            prior = 15.0
            u = dot / np.sqrt(norm + prior**-2)
            ll.append(0.5 * u**2 + log_ndtr(u) + np.log(2) - 0.5 * np.log1p(prior**2 * norm))
        ll = np.array(ll)
        curves.append(ll)
        peak = ll.max(0)
        single = logsumexp(ll, axis=0)
        probability = np.exp(single - logsumexp(single))
        v16, v84 = np.interp([0.16, 0.84], np.cumsum(probability) - probability * 0.5, grid)
        summary.append(
            dict(
                v16=v16,
                v84=v84,
                v_peak=grid[np.argmax(peak)],
                peak_logLR=peak.max(),
                sample_v=v.tolist(),
                residual=(y / np.sqrt(w)).tolist(),
                noise=(1 / np.sqrt(w)).tolist(),
            )
        )
    # Shared width, common systemic offset, independent per-exposure amplitudes.
    K = np.arange(-500, 500.01, spacing)
    gamma = np.arange(-200, 200.01, spacing)
    days = np.array([r["day"] for r in rows])
    exp = np.array([r["exp"] for r in rows])

    def one(delta=0.0, extra=0.0, fold=1):
        terms = []
        for row, ll in zip(rows, curves):
            amp = np.sinc(row["s"] / (60 * PER * fold)) * np.sin(
                2 * np.pi * (phase(row["t"], PER * fold) + 0.335 * (1 - 1 / fold) + delta)
            )
            loc = K[:, None] * amp + gamma
            spectra = []
            for g in ll:
                if extra:
                    g = np.log(gaussian_filter1d(np.exp(g), extra / 2.5, mode="nearest"))
                spectra.append(np.interp(loc, grid, g))
            terms.append(spectra)
        return np.array(terms)

    def report(A, which):
        m = A[which].sum(0)
        h = logsumexp(m, axis=(0, 2)) - np.log(len(widths) * len(gamma))

        def integral(mask):
            return logsumexp(h[mask]) - np.log(mask.sum())

        z = [integral(K > 0), integral(K < 0), integral(K == 0), 0.0]

        def quant(b, axis):
            w = np.exp(b - logsumexp(b))
            p = np.cumsum(w) - w / 2
            return np.interp([0.025, 0.16, 0.5, 0.84, 0.975], p, axis).tolist()

        return dict(
            stationary_gamma=quant(logsumexp(m[:, K == 0, :][:, 0, :], axis=0), gamma),
            K=quant(h, K),
            gamma=quant(logsumexp(m, axis=(0, 1)), gamma),
            log_evidence=z,
            equal=np.exp(z - logsumexp(z)).tolist(),
            skeptical=np.exp(
                z + np.log([0.01, 0.24, 0.5, 0.25]) - logsumexp(z + np.log([0.01, 0.24, 0.5, 0.25]))
            ).tolist(),
        )

    tests = {}
    for extra in (0.0, 35.0):
        A = one(extra=extra)
        if line == 0 and order == 2 and scale == 1 and not sky and ref == 250 and extra == 35:
            from itertools import permutations, product

            # Permute the assigned orbital phases only within a night, conditioning
            # on the exposure-specific broadened profile and shared wavelength grid.
            tables = [list(permutations(np.where(days == night)[0])) for night in np.unique(days)]
            amps = np.array(
                [np.sin(2 * np.pi * r["phase"]) * np.sinc(r["s"] / (60 * PER)) for r in rows]
            )
            # Precompute every allowed pairing of data with phase, for the
            # registered direction against a common static line.
            samples = {}
            for i, ll in enumerate(curves):
                vals = np.log(gaussian_filter1d(np.exp(ll), 35 / 2.5, axis=-1, mode="nearest"))
                for j in np.where(days == days[i])[0]:
                    loc = K[K > 0, None] * amps[j] + gamma
                    samples[i, j] = np.array([np.interp(loc, grid, g) for g in vals])

            def merit(perm):
                return logsumexp(sum(samples[i, j] for i, j in enumerate(perm)))

            m0 = merit(range(len(rows)))
            vals = [merit(sum(p, ())) - m0 for p in product(*tables)]
            tests["reorder"] = dict(
                trials=len(vals),
                as_good=sum(int(v >= -1.0e-8) for v in vals),
                delta=sorted(vals, reverse=True)[:5],
            )
        for label, sel in [
            ("all", exp > 0),
            ("clean", ~np.isin(exp, [326388, 326347])),
            ("minus388", exp != 326388),
            ("minus347", exp != 326347),
            *[(str(day), days == day) for day in np.unique(days)],
            *[(f"drop{day}", days != day) for day in np.unique(days)],
        ]:
            tests[f"{label}_{int(extra)}"] = report(A, sel)
    if line == 0 and order == 2 and scale == 1 and not sky and ref == 250:
        for shift in [-0.03, 0.03, 0.25]:
            tests["shift" + str(shift)] = report(one(shift, 35), exp > 0)
        for fold in [2, 0.5]:
            tests["fold" + str(fold)] = report(one(0.0, 35, fold), exp > 0)

    def aliases():
        # Integrate unknown phase and common systemic velocity. Allow a shared drift per night.
        # A symmetric phase prior means only positive amplitudes are needed.
        k = np.arange(5.0, 501.0 if ref else 701.0, 10.0)
        g = np.arange(-200.0, 201.0, 5.0)
        n_phase = 96 if ref else 192
        ph = np.arange(n_phase) / n_phase
        noise = 35.0
        prof = []
        for ll in curves:
            convolved = gaussian_filter1d(np.exp(ll), noise / 2.5, axis=1, mode="nearest")
            prof.append(np.log(convolved))
        result = {}
        for fold in [1, 2, 0.5]:

            def evaluate(delta):
                m = np.zeros((len(widths), len(k), len(g)))
                for d in np.unique(days):
                    q = np.zeros_like(m)
                    for i in np.where(days == d)[0]:
                        row = rows[i]
                        theta = ((row["t"] - 59276) * 1440 / PER - 0.335) / fold + delta
                        amp = np.sinc(row["s"] / (60 * PER * fold)) * np.sin(2 * np.pi * theta)
                        loc = k[:, None] * amp + g
                        q += np.array([np.interp(loc, grid, z) for z in prof[i]])
                    m += np.log(
                        gaussian_filter1d(np.exp(q), 5.0, axis=-1, mode="constant", cval=0.0)
                    )
                return logsumexp(m, axis=(0, 2)) - np.log(m.size)

            joint = np.array([evaluate(delta) for delta in ph])
            values = logsumexp(joint, axis=1)
            kw = np.exp(logsumexp(joint, axis=0) - logsumexp(joint))
            norm = logsumexp(values)
            result[str(fold)] = dict(
                log_mean=norm - np.log(len(ph)),
                K=np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(kw) - kw / 2, k).tolist(),
                best_phase=ph[values.argmax()],
                by_phase=values.tolist(),
                mass_near_expected=np.exp(logsumexp(values[np.minimum(ph, 1 - ph) <= 0.05]) - norm),
            )
        logs = np.array([result[str(h)]["log_mean"] for h in (1, 2, 0.5)])
        for name, prior in [("equal", [1, 1, 1]), ("skeptical", [0.01, 0.89, 0.1])]:
            logwt = logs + np.log(prior)
            result[name] = np.exp(logwt - logsumexp(logwt)).tolist()
        return result

    return dict(
        points=summary,
        tests=tests,
        free_phase=aliases()
        if line == 0 and spacing == 5.0 and scale == 1 and order == 2 and not sky
        else {},
    )


def main():
    r = sample()
    out = dict(
        rows=[{k: v for k, v in row.items() if k not in ("lines", "sky")} for row in r],
        absorption=absorb(r),
    )
    for cut, q in out["absorption"].items():
        print(
            cut,
            [
                (k, np.round(v["b"], 1), np.round(v["sd"], 1), round(v["chi2"], 1))
                for k, v in q["fits"].items()
                if k in ["1_locked_15", "1_free_15", "1_locked_35"]
            ],
            flush=True,
        )
    for key, opt in [
        ("Ha", {}),
        ("Hb", dict(line=1)),
        ("stress", dict(scale=1.5)),
        ("linear", dict(order=1)),
        ("sky", dict(sky=True, scale=1.5)),
        ("unsmeared", dict(ref=0.0)),
        ("fine", dict(spacing=2.5)),
    ]:
        v = emission(r, **opt)
        out[key] = v
        for label, st in v["tests"].items():
            if label == "all_35" or (
                key == "Ha"
                and label in ("all_0", "clean_35", "59275_35", "59293_35", "shift0.25", "fold2")
            ):
                print(key, label, np.round(st["K"], 1), np.round(st["log_evidence"], 2), flush=True)
    print("free phase model weights", out["Ha"]["free_phase"]["equal"], flush=True)
    (Z / "pair.json").write_text(
        json.dumps(out, allow_nan=False, indent=2), encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    main()
