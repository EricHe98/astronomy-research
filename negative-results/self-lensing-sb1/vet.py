"""Retrospective tests on every joint trigger. No clock search or template adjustment in V."""

import json
import sys
from pathlib import Path

import numpy as np


def profile(curves, fit):
    from pulse import scatter

    # Bin in units of the fitted width, after removing a local level only.
    # Do not fit the original sloping baseline here. It may include a deep eclipse.
    edges = np.arange(-4.125, 4.126, 0.25)
    rows = []
    for r in fit["events"]:
        c = curves[r["sector"]]
        x = (c.t - r["t"]) / fit["width"]
        nearby = abs(x) <= 4.125
        x, y = x[nearby], c.y[nearby]
        level = np.median(y[abs(x) > 0.75])
        for j, (a, b) in enumerate(zip(edges, edges[1:])):
            z = y[(x >= a) & (x < b)] - level
            if not len(z):
                continue
            err = max(
                r["se"], 1.253 * c.white / np.sqrt(len(z)), 1.253 * scatter(z) / np.sqrt(len(z))
            )
            rows.append([j, r["sector"], np.median(z), err, len(z)])
    rows = np.array(rows)
    out = []
    for j in np.unique(rows[:, 0]):
        z = rows[rows[:, 0] == j]
        weights = z[:, 3] ** -2
        y = np.average(z[:, 2], weights=weights)
        # Cluster scatter of repeated epochs by sector (same-sector events share calibration).
        g = np.unique(z[:, 1])
        var = 1 / weights.sum()
        if len(g) > 1:
            residual = weights * (z[:, 2] - y)
            var = max(
                var,
                len(g)
                / (len(g) - 1)
                * sum(residual[z[:, 1] == s].sum() ** 2 for s in g)
                / weights.sum() ** 2,
            )
        out.append([float(j * 0.25 - 4), y, np.sqrt(var), int(z[:, 4].sum()), len(g)])
    return out


def alternatives(d, v):
    # Descriptive fits only. Bins share baselines, eclipse location is searched,
    # so neither chi-square differences nor exp(-chi2/2) are calibrated odds.
    a = np.array(d + v)
    x, y, e = a[:, :3].T

    def linear(name, extra, positive=True):
        X = np.column_stack([np.ones(len(x)), x, *extra])
        b = np.linalg.lstsq(X / e[:, None], y / e, rcond=None)[0]
        if positive and b[-1] < 0:
            b[:-1] = np.linalg.lstsq(X[:, :-1] / e[:, None], y / e, rcond=None)[0]
            b[-1] = 0.0
        return dict(name=name, cost=float(np.sum(((X @ b - y) / e) ** 2)), coeff=b.tolist())

    # Integrate the templates across 0.25-width display bins.
    def box(x0, w):
        return np.clip(
            4 * (np.minimum(x + 0.125, x0 + w / 2) - np.maximum(x - 0.125, x0 - w / 2)), 0.0, 1.0
        )

    fit = [
        linear("flat", [], False),
        linear("pulse", [box(0, 1)]),
        linear("smooth", [x**2, x**3, x**4], False),
    ]
    dips = []
    for center in np.arange(-3, 3.01, 0.125):
        for width in [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0]:
            dips.append(dict(linear("dip", [-box(center, width)]), center=center, width=width))
    fit.append(min(dips, key=lambda r: r["cost"]))
    flares = []
    for center in [-0.5, -0.25, 0, 0.25]:
        for width in [0.25, 0.5, 1.0, 2.0]:
            flare = np.where(x < center, 0.0, np.exp(-(x - center) / width))
            flares.append(dict(linear("flare", [flare]), center=center, width=width))
    fit.append(min(flares, key=lambda r: r["cost"]))
    return sorted(fit, key=lambda r: r["cost"])


def physical_check(o, model, joint, w):
    from orbits import GM, RSUN, C
    from population import lens

    # Central chord maximizes duration. Extreme amplification envelope ignores
    # occultation, sets I(0)/<I> = 1.5, and allows a smaller primary.
    high = lens(o, 1.5 * model["m1"], 0.65 * model["r1"])
    ceiling = 3000 * high["re"] ** 2 / high["r1"] ** 2
    # Mass lower estimate at nominal separation, ignoring occultation and dilution.
    min_mass = joint["ppt"] * model["r1"] ** 2 * C**2 * RSUN / (12000 * GM * model["sep"])
    return dict(
        model={k: float(v) if np.isfinite(v) else None for k, v in model.items()},
        optimistic_ppt=ceiling,
        nominal_separation_min_mass=min_mass,
        width_ratio=w / model["duration"],
        overbright=joint["ppt"] - 3 * joint["se"] > ceiling,
    )


def audit(o, d, v, tab):
    from hunt import lookup
    from orbits import timing
    from population import params, polarity

    tic = d["tic"]
    data = lookup(o, tic, "D", d)[0]
    val = lookup(o, tic, "V", v)[0]
    a, b = d["fit"], v["fit"]
    dp = profile(data, a)
    vp = profile(val, b)
    tests = alternatives(dp, vp)
    return dict(
        id=o["id"],
        tic=tic,
        period=o["period"],
        eccentricity=o["e"],
        mass_function=o["fm"],
        physical=physical_check(o, params(o, tab), v["joint"], a["width"]),
        symmetry=polarity(a, b, data, val),
        D=dp,
        V=vp,
        models=tests,
        forecasts=[
            [r["sector"], r["cycle"], r["t"], timing(o, r["cycle"])]
            for r in a["events"] + b["events"]
        ],
    )


def eclipse_test(o, d, v):
    # Retrospective stress test only. Compare unfiltered SAP and processed data
    # on identical timestamps, preserving the original D/V assignment.
    import hashlib

    from astropy.coordinates import SkyCoord, get_body_barycentric
    from astropy.io import fits
    from astropy.time import Time
    from astropy.wcs import WCS
    from light import F, paths
    from orbits import P, rvfit, tap

    sid = o["id"]
    tic = d["tic"]
    fit = d["fit"]
    w = fit["width"]
    rv = rvfit(sid)
    field = tap("field", [o["ra"], o["dec"], 0.03], f"field{sid}")
    delta = (
        np.hypot((field.ra - o["ra"]) * np.cos(np.deg2rad(o["dec"])), field.dec - o["dec"]) * 3600
    )
    neighbors = [
        [str(int(row.source_id)), sep, row.phot_g_mean_mag]
        for row, sep in zip(field.itertuples(), delta)
        if 0.1 < sep < 63
    ]
    data = []
    pixels = []
    grid = np.arange(-5, 5.01, 0.25)
    for part, rec in zip("DV", (d, v)):
        for evt in rec["fit"]["events"]:
            s = evt["sector"]
            m = next(a for a in rec["inputs"] if a["sector"] == s)
            if m["kind"] == "qlp":
                f = F / Path(paths(tic, s)["qlp"]).name
                with fits.open(f, memmap=False) as h:
                    z = h[1].data
                    a = z["SAP_FLUX"].astype("<f8")
                    a[np.isnan(a)] = np.nan
                    b = z[m["key"]].astype(float)
                    ok = (z["QUALITY"] == 0) & np.isfinite(z["TIME"] + a + b) & (a > 0) & (b > 0)
                    t = z["TIME"][ok].astype(float)
                    x = (t - evt["t"]) / w

                    def summarize(y):
                        y = 1000 * (y[ok] / np.median(y[ok]) - 1)
                        lo = (x > -5.5) & (x < -3.7)
                        hi = (x > 0.5) & (x < 2.3)
                        if min(lo.sum(), hi.sum()) < 3:
                            return None
                        yl, yr = np.median(y[lo]), np.median(y[hi])
                        slope = (yr - yl) / (np.median(x[hi]) - np.median(x[lo]))
                        y = y - yl - slope * (x - np.median(x[lo]))

                        def med(ix):
                            return float(np.median(y[ix])) if ix.sum() >= 2 else None

                        return dict(
                            dip=med((x > -2.8) & (x < -0.8)),
                            pulse=med(abs(x) < 0.5),
                            bins=[med(abs(x - g) < 0.125) for g in grid],
                        )

                    data.append(
                        dict(
                            sector=s,
                            part=part,
                            sap_sha=hashlib.sha256(a.tobytes()).hexdigest(),
                            sap=summarize(a),
                            processed=summarize(b),
                        )
                    )
            if m["kind"] != "cut":
                continue
            with fits.open(P / f"lc{sid}_{s}.fits", memmap=False) as hd:
                z = hd[1].data
                x0, y0 = WCS(hd[2].header).all_world2pix([[o["ra"], o["dec"]]], 0)[0]
                t = z["TIME"].astype(float) - z["TIMECORR"]
                ok = (z["QUALITY"] == 0) & np.isfinite(t)
                t = t[ok]
                bc = (
                    get_body_barycentric(
                        "earth", Time(t + 2457000, format="jd", scale="tdb")
                    ).xyz.value.T
                    @ SkyCoord(o["ra"], o["dec"], unit="deg").cartesian.xyz.value
                )
                x = (t + bc * 499.004784 / 86400 - evt["t"]) / w
                a = z["FLUX"][ok].astype(float)
                yp, xp = np.indices(a.shape[1:])
                r = np.hypot(xp - x0, yp - y0)
                a -= np.nanmedian(a[:, r >= 2.7], axis=1)[:, None, None]
                y = np.sum(a[:, r < 1.8], axis=1)
                sel = (x > -2.8) & (x < -0.8)
                left = (x > -5.5) & (x < -3.7)
                right = (x > 0.5) & (x < 2.3)
                assert min(mask.sum() for mask in (sel, left, right)) >= 3
                diff = (np.median(a[left], axis=0) + np.median(a[right], axis=0)) / 2 - np.median(
                    a[sel], axis=0
                )
                wt = np.maximum(diff, 0) * (r < 2.4)
                base = (np.median(y[left]) + np.median(y[right])) / 2
                pixels.append(
                    dict(
                        sector=s,
                        part=part,
                        loss=1000 * (1 - np.median(y[sel]) / base),
                        center=1000 * (np.median(y[abs(x) < 0.5]) / base - 1),
                        dx=(xp * wt).sum() / wt.sum() - x0,
                        dy=(yp * wt).sum() / wt.sum() - y0,
                        difference=diff.tolist(),
                    )
                )
    return dict(
        rv=rv,
        field=sorted(neighbors, key=lambda r: r[1]),
        pixels=pixels,
        public=data,
        x=grid.tolist(),
    )


def review(groups):
    from calibrate import plan
    from hunt import frozen, save
    from orbits import P, digest
    from population import stellar

    roster = plan()
    tab = stellar()
    root = P / "audits"
    root.mkdir(exist_ok=True)
    sample = []
    for tic, r in json.loads((P / "benchmark.json").read_text()).items():
        d, v = [
            dict(id=r["source_id"], tic=int(tic), inputs=r[a + "_inputs"], failed={}, fit=r[a])
            for a in "DV"
        ]
        v["joint"] = r["joint"]
        sample.append((d, v))
    if any(g in ("fast", "faint") for g in groups):
        import pandas as pd

        roster.update(plan("fast"))
        tab = pd.concat([tab, stellar(True)], verify_integrity=True)
    for group in groups:
        for f in sorted((P / f"{group}_V").glob("*.json")):
            v = json.loads(f.read_text())
            if not v["joint"]["passed"]:
                continue
            path = frozen(v["id"], group)
            assert v["forecast_sha"] == digest(path)
            sample.append((json.loads(path.read_text()), v))
    for d, v in sample:
        path = root / f"{d['id']}.json"
        if not path.exists():
            save(path, audit(roster[str(d["id"])], d, v, tab))
        r = json.loads(path.read_text())
        print(
            d["tic"],
            round(v["joint"]["ppt"], 3),
            r["symmetry"]["balanced"],
            r["physical"]["overbright"],
            [(m["name"], round(m["cost"], 1)) for m in r["models"][:2]],
            flush=True,
        )


def uncertainty(stars, group):
    # Keep the three repeats together. Also group by first discovery sector.
    data = [r for r in stars.values() if r["group"] == group and "simulation" in r]
    y = np.array([[event["results"] for event in r["simulation"]["injected"]] for r in data])[
        :, :, :5, 3
    ].mean(1)
    first = np.array([r["orbit"]["events"][0][0] for r in data])
    est = y.mean(0)
    se = y.std(0, ddof=1) / np.sqrt(len(y))
    sectors = np.unique(first)
    leave = np.array([y[first != s].mean(0) for s in sectors])
    cluster = leave.std(0) * np.sqrt(len(sectors) - 1)
    return np.array([est, np.maximum(se, cluster)])


def plot(z, target, selected=264171075):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle
    from matplotlib.ticker import MaxNLocator

    blue = "#12699B"
    green = "#0D8275"
    red = "#AE422D"
    ink = "#142A40"
    gray = "#536779"
    gold = "#C87B21"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.2,
            "axes.labelcolor": ink,
            "axes.titlecolor": ink,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#AABDC9",
            "xtick.color": gray,
            "ytick.color": gray,
            "text.color": ink,
            "axes.titleweight": "bold",
            "axes.titlesize": 13,
        }
    )
    fig, axes = plt.subplots(3, 2, figsize=(13.2, 12.4))
    fig.subplots_adjust(left=0.09, right=0.973, bottom=0.088, top=0.843, wspace=0.225, hspace=0.55)
    fig.text(
        0.054, 0.952, "When a white dwarf passes in front of a star", fontsize=23, weight="bold"
    )
    fig.text(
        0.055,
        0.92,
        "A real pulse rises above nearby starlight. Processing a deep dip can make its end look like a pulse.",
        fontsize=12,
        color=gray,
    )
    diag = fig.add_axes([0.796, 0.912, 0.18, 0.077], aspect="equal")
    diag.set_xlim(-1.2, 4.3)
    diag.set_ylim(-1, 1)
    diag.axis("off")
    diag.add_patch(Circle((-0.2, 0), 0.87, fc="#F7C874", ec=gold))
    diag.add_patch(Circle((1.86, 0), 0.105, fc="white", ec=blue, lw=1.6))
    for s in (-1, 1):
        diag.plot([0.5, 1.86, 3.95], [s * 0.14, s * 0.38, 0], color=blue, lw=1.25)
    diag.scatter(4, 0, s=24, c=ink)
    diag.text(1.88, -0.95, "Schematic", fontsize=8, ha="center", color=gray)
    legend = [
        Line2D([], [], marker=m, ls="", color=c, label=n, ms=6)
        for m, c, n in [("o", blue, "Discovery"), ("D", green, "Withheld")]
    ]
    legend += [
        Line2D([], [], ls=ls, color=c, label=n, lw=2)
        for ls, c, n in [
            ("-", ink, "Pulse fit (A, B, E, F)"),
            ("--", red, "Shifted eclipse (A, B, E, F)"),
        ]
    ]
    fig.legend(
        handles=legend, ncol=4, frameon=False, loc="center left", bbox_to_anchor=(0.045, 0.89)
    )
    mimic = next(r["inspection"] for r in z["stars"].values() if r["D"]["tic"] == selected)
    for ax, row, title in zip(
        [axes[0, 0], axes[0, 1], axes[1, 0], axes[2, 0], axes[2, 1]],
        [
            z["controls"]["272090787"],
            z["controls"]["382044802"],
            mimic,
            z["stars"]["2242646452402754688"]["audit"],
            z["secondary"]["stars"]["6227983336925215616"]["audit"],
        ],
        [
            "A   Known lens  ·  SLB5",
            "B   Known lens  ·  SLB6",
            f"C   The hidden dip  ·  TIC {selected}",
            "E   Above the lens prediction  ·  TIC 230052716",
            "F   Two cycles in one sector  ·  TIC 70301206",
        ],
    ):
        ax.set_title(title, loc="left", pad=10)
        if row is mimic:
            ax.axvspan(-0.5, 0.5, color="#E9F1F6")
            for part, c, dx, m in [("D", blue, -0.033, "o"), ("V", green, 0.033, "D")]:
                for key in ("sap", "processed"):
                    a = np.array(
                        [r[key]["bins"] for r in row["public"] if r["part"] == part and r[key]],
                        float,
                    )
                    rng = np.random.default_rng(38204)
                    # Every displayed profile here contains at most one event per sector.
                    med = np.nanmedian(a, axis=0)
                    se = np.nanstd(
                        np.nanmedian(a[rng.integers(0, len(a), (800, len(a)))], axis=1), axis=0
                    )
                    x = np.array(row["x"])
                    use = (abs(x) <= 4) & (np.isfinite(a).sum(0) >= 5)
                    ax.errorbar(
                        x[use] + dx,
                        med[use],
                        yerr=se[use],
                        color=c,
                        ls="-" if key == "sap" else ":",
                        lw=0.9,
                        marker=m,
                        ms=3.3,
                        mfc=c if key == "sap" else "white",
                        elinewidth=0.8,
                        mew=0.75,
                        capsize=1.25,
                    )
            ax.text(
                0.57,
                0.38,
                "Open · detrended\nFilled · aperture flux",
                transform=ax.transAxes,
                color=ink,
                fontsize=9.5,
            )
            ax.text(
                0.57,
                0.13,
                "The apparent peak follows\na 1% loss of light.",
                transform=ax.transAxes,
                color=gray,
                fontsize=9.5,
            )
            ax.set_xlim(-4.22, 4.22)
            ax.set_xticks(range(-4, 5))
            ax.set_ylabel("Relative light (ppt)")
            ax.set_xlabel("Time from forecast center (fitted pulse widths)")
            ax.grid(axis="y", color="#DDE6EB", lw=0.75)
            continue
        for part, c, dx, m in [("D", blue, -0.033, "o"), ("V", green, 0.033, "D")]:
            x, y, e, _, _ = np.array(row[part]).T
            ax.errorbar(
                x + dx,
                y,
                yerr=e,
                ls="none",
                marker=m,
                color=c,
                ms=3.7,
                mew=0.5,
                mec="white",
                elinewidth=1,
                alpha=0.92,
                capsize=1.5,
                zorder=4,
            )
        ax.axvspan(-0.5, 0.5, color="#E9F1F6")
        for name in ("pulse", "dip"):
            r = next(m for m in row["models"] if m["name"] == name)
            x = np.linspace(-4, 4, 500)
            x0 = r.get("center", 0.0)
            w = r.get("width", 1.0)
            area = np.clip(
                4 * (np.minimum(x + 0.125, x0 + w / 2) - np.maximum(x - 0.125, x0 - w / 2)), 0, 1
            )
            i, j, k = r["coeff"]
            ax.plot(
                x,
                i + j * x + (k if name == "pulse" else -k) * area,
                ls="-" if name == "pulse" else "--",
                lw=1.8,
                c=ink if name == "pulse" else red,
                zorder=3,
            )
        ax.set_xlim(-4.22, 4.22)
        ax.set_xticks(range(-4, 5))
        ax.set_xlabel("Time from forecast center (fitted pulse widths)")
        ax.set_ylabel("Relative light (ppt)")
        ax.yaxis.set_major_locator(MaxNLocator(6))
        ax.grid(axis="y", color="#DDE6EB", lw=0.75)
    lo, hi = zip(*(ax.get_ylim() for ax in axes[2]))
    for ax in axes[2]:
        ax.set_ylim(min(lo), max(hi))
    ax = axes[1, 1]
    ax.set_title("D   Recovery in the primary survey", loc="left", pad=10)
    for g, c, name, dx in [
        ("dwarf", blue, "Higher gravity", -0.013),
        ("other", gold, "Remaining stars", 0.013),
    ]:
        if not any(r["group"] == g and "simulation" in r for r in z["stars"].values()):
            continue
        y, e = uncertainty(z["stars"], g)
        ax.errorbar(
            np.array([0.2, 0.4, 0.7, 1.0, 1.5]) + dx,
            100 * y,
            100 * e,
            fmt="o-",
            lw=1.7,
            color=c,
            label=name,
            capsize=3,
            ms=5,
        )
    ax.set_xticks([0.2, 0.4, 0.7, 1.0, 1.5])
    ax.set_xlabel("Injected height before limb darkening (ppt)")
    ax.set_ylabel("Correct and balanced (%)")
    ax.set_ylim(bottom=-2)
    ax.grid(axis="y", color="#DDE6EB", lw=0.75)
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    fig.text(
        0.054,
        0.03,
        "1 ppt = 0.1% of the star’s light. E and F share a vertical scale. Points shift slightly sideways for legibility. Shading marks the locked pulse window.",
        color=gray,
        fontsize=10,
    )
    fig.savefig(target, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    if "--plot" in sys.argv:
        import gzip

        from verify import FILE

        plot(json.loads(gzip.decompress(FILE.read_bytes())), FILE.with_name("pulses.png"))
    else:
        review(sys.argv[1:])
