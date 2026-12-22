"""One evidence figure. All plots use measured or exposure-integrated quantities."""

import json

import matplotlib
from astropy.time import Time

from archive import DAY, HERE, P, series, target
from clock import distances, measured, seal
from diagnostics import column, smooth
from physical import quantities
from validate import fraction, projection

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Circle, FancyArrowPatch
from matplotlib.ticker import MultipleLocator

NAVY = "#12263d"
INK = "#19334b"
GREY = "#51677c"
GRID = "#dfe7ed"
BLUE = "#2259bb"
TEAL = "#007c73"
OCHRE = "#a45b1e"
PAPER = "#ffffff"
E, PER, DP = seal["epoch"]
PLOT = {}


def style(ax):
    ax.tick_params(labelsize=10.5, length=0, pad=7, colors=GREY)
    ax.grid(axis="y", color=GRID, lw=0.85)
    ax.set_axisbelow(True)
    for key, line in ax.spines.items():
        line.set_visible(key == "bottom")
        line.set_color("#a8b9c5")


def header(fig, x, y, l, title):
    fig.text(x, y, l, fontsize=12, color=TEAL, weight="bold", va="baseline")
    fig.text(x + 0.026, y, title, fontsize=15, weight="bold", color=INK, va="baseline")


def orbit(ax):
    m = quantities()["2"]
    ax.set(xlim=(-99, 99), ylim=(-47, 47), aspect="equal")
    ax.axis("off")
    a = m["sep_km"] / 2000.0
    r = m["equal_cold_radius_km"] / 1000.0
    ax.plot([-a, a], [3, 3], color="#7897ac", lw=1, ls=(0, (2, 3)), zorder=1)
    for side in [-1, 1]:
        # Face-on snapshot. The circles are scaled to the isolated equal-mass example.
        x = side * a
        ax.add_patch(Circle((x, 3), r, facecolor="#d8edff", edgecolor=BLUE, lw=1.7, zorder=3))
        ax.add_patch(
            Circle((x - 0.17 * r, 3 + 0.17 * r), r * 0.68, facecolor="#f7fcff", lw=0, zorder=4)
        )
        ax.add_patch(
            Arc(
                (0, 3),
                2 * a,
                2 * a,
                theta1=10 if side > 0 else 190,
                theta2=28 if side > 0 else 208,
                color=BLUE,
                lw=1.4,
            )
        )
        ang = np.deg2rad(27 if side > 0 else 207)
        p = a * np.array([np.cos(ang), np.sin(ang)]) + [0, 3]
        ax.add_patch(
            FancyArrowPatch(
                p,
                p + [-2 * np.sin(ang), 2 * np.cos(ang)],
                arrowstyle="-|>",
                mutation_scale=13,
                lw=1.4,
                color=BLUE,
            )
        )
    ax.annotate("", (a, 21), (-a, 21), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1))
    ax.text(0, 25, "126,000 km apart", ha="center", size=11.5, color=INK, weight="bold")
    ax.text(0, 7, "12 min 44 s", ha="center", size=16, color=BLUE, weight="bold")
    ax.text(0, -5, "per orbit", ha="center", size=10.5, color=GREY)
    ax.add_patch(Circle((-28, -22), 6.371, facecolor="#9fdccc", edgecolor=TEAL, lw=1.2))
    ax.text(-17, -22, "Earth for scale", size=11, va="center", color=GREY)
    ax.text(
        0, -43, "Illustration assuming two equal white dwarfs", size=10.4, color=GREY, ha="center"
    )


def folded(ax):
    b = measured(series(target()))
    d, _ = distances(b.t.to_numpy(), E, PER, DP)
    b["d"] = d
    b["visit_group"] = np.cumsum(np.r_[True, np.diff(b.t) > 5 * DAY])
    v = seal["gauss"]
    xx = np.linspace(-52, 52, 500)
    p = fraction(E + xx, np.full(len(xx), 4.42), blur=False)
    coef, _ = smooth(b, 3)
    y = column(E + xx, np.full(len(xx), 4.42), 3) @ coef
    ax.plot(xx, 100 * (1.0 - p), lw=2.7, color=BLUE, label="Eclipse fit")
    ax.plot(
        xx, 100 * (1.0 - y) / (1.0 - v[5]), lw=1.9, color=OCHRE, ls=(0, (4, 2)), label="Smooth wave"
    )
    PLOT["fold"] = dict(
        bins=[],
        curve_s=xx.round(4).tolist(),
        eclipse_pct=(100 * (1 - p)).round(5).tolist(),
        wave_pct=(100 * (1 - y) / (1 - v[5])).round(5).tolist(),
    )
    for left in np.arange(-50, 50, 4):
        g = b[b.d.between(left, left + 4, inclusive="left")].copy()
        if len(g) < 3:
            continue
        w = g.error.to_numpy() ** -2
        z = g.loss.to_numpy()
        value = np.average(z, weights=w)
        h = g.visit_group.to_numpy()
        jack = [np.average(z[h != i], weights=w[h != i]) for i in np.unique(h) if np.any(h != i)]
        sd = max(w.sum() ** -0.5, np.std(jack) * np.sqrt(len(jack) - 1) if len(jack) > 1 else 0.0)
        PLOT["fold"]["bins"].append(
            dict(
                n=len(g),
                groups=len(np.unique(h)),
                seconds=np.average(g.d, weights=w),
                pct=100 * (1 - value) / (1 - v[5]),
                se_pct=100 * sd / (1 - v[5]),
            )
        )
        ax.errorbar(
            np.average(g.d, weights=w),
            100 * (1 - value) / (1.0 - v[5]),
            yerr=100 * sd / (1.0 - v[5]),
            color=INK,
            fmt="o",
            ms=4.4,
            mew=0.9,
            ecolor=GREY,
            capsize=2,
            zorder=4,
        )
    ax.set(
        xlim=(-51, 51),
        ylim=(49, 114),
        xlabel="Seconds from the expected dip",
        ylabel="Light remaining (%)",
    )
    ax.legend(loc="lower right", fontsize=9.5, frameon=False, handlelength=2.5, borderpad=0.15)
    style(ax)


def timing(ax):
    z = pd.read_csv(P / "centres.csv")
    t = z.t.to_numpy()
    yr = lambda x: Time(x / DAY + 2459000.5, format="jd", scale="tdb").jyear
    a = np.linspace(t.min(), t.max(), 600)
    u = (a - E) / PER
    delay = 0.5 * DP * PER * u**2
    sd = projection(a)
    # Compare the best linear trend in this set of assigned cycle numbers.
    # A straight line here corresponds to any constant period in that family.
    err = np.column_stack([z.oc - z.lo, z.hi - z.oc]).clip(0.2)
    sigma = np.hypot(err.mean(1), 1.0)
    coef = np.polyfit((t - E) / DAY, z.oc, 1, w=1 / sigma)
    PLOT["timing"] = dict(
        bjd_tdb=(2459000.5 + t / DAY).round(9).tolist(),
        error_s=np.hypot(err, 1.0).round(5).tolist(),
        jyear=yr(a).round(7).tolist(),
        curve_s=delay.round(5).tolist(),
        sigma_s=sd.round(5).tolist(),
        linear_s=np.polyval(coef, (a - E) / DAY).round(5).tolist(),
    )
    ax.fill_between(yr(a), delay - sd, delay + sd, alpha=0.18, color=BLUE, lw=0)
    ax.plot(yr(a), delay, color=BLUE, lw=2.5, label="Shortening interval")
    ax.plot(
        yr(a),
        np.polyval(coef, (a - E) / DAY),
        lw=1.9,
        color=OCHRE,
        ls=(0, (4, 2)),
        label="Best straight line",
    )
    ax.errorbar(
        yr(t),
        z.oc,
        yerr=np.hypot(err.T, 1.0),
        fmt="o",
        color=INK,
        ecolor=GREY,
        capsize=2.4,
        ms=5.1,
        mew=0.95,
        zorder=4,
    )
    ax.set(ylim=(-73, 11), xlabel="Year of Gaia observation", ylabel="Timing difference (seconds)")
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.legend(loc="lower center", fontsize=9.8, frameon=False, borderpad=0.18)
    style(ax)


def ground(ax):
    b = pd.read_csv(P / "decam.csv").sort_values("mjd").reset_index(drop=True)
    w = b.error**-2

    def centered(y):
        return y - (y * w).groupby(b.band).transform("sum") / w.groupby(b.band).transform("sum")

    obs = centered(b.loss)
    pred = centered(b.pred)
    ensemble = json.loads((P / "forecast.json").read_text())["all"]
    original = pd.read_csv(P / "decam.csv")
    assert original.exposure.to_list() == b.exposure.to_list()
    alt = np.array(ensemble["local"]["mean"])
    b["observed_pct"] = 100 * (1 - np.exp(-obs))
    b["minus_pct"] = 100 * np.exp(-obs) * np.expm1(b.error)
    b["plus_pct"] = -100 * np.exp(-obs) * np.expm1(-b.error)
    b["frozen_pct"] = 100 * (1 - np.exp(-pred))
    b["local_pct"] = 100 * (1 - np.exp(-alt))
    b["bjd_tdb"] = 2459000.5 + b.t / DAY
    PLOT["decam"] = b[
        "exposure campaign filter bjd_tdb dt controls observed_pct minus_pct plus_pct frozen_pct local_pct".split()
    ].to_dict("records")
    xpos = np.arange(len(b))
    # All source errors including the reference-star floor, before subtracting
    # a filter mean. Display each measurement once even for low leverage.
    ax.axvspan(5.5, 20.5, color="#edf5f6", zorder=-2)
    ax.axhline(0, color=GREY, lw=1.0, ls=(0, (4, 2)))
    ax.scatter(
        xpos + 0.24, b.local_pct, marker="_", s=56, lw=2, color=OCHRE, zorder=4, label="Steady"
    )
    ax.errorbar(
        xpos - 0.23,
        100 * (1 - np.exp(-obs)),
        yerr=100
        * np.vstack([np.exp(-obs) * np.expm1(b.error), np.exp(-obs) * (-np.expm1(-b.error))]),
        fmt="o",
        mew=0.9,
        ms=4.7,
        color=INK,
        ecolor=GREY,
        capsize=2.2,
        label="DECam",
        zorder=4,
    )
    ax.scatter(
        xpos,
        100 * (1 - np.exp(-pred)),
        marker="D",
        s=39,
        color=TEAL,
        edgecolors="white",
        lw=0.65,
        zorder=5,
        label="Frozen",
    )
    ax.text(13, 18.2, "One night in 2018", color=TEAL, ha="center", fontsize=10.2)
    ax.set(
        xticks=xpos,
        xticklabels=b["filter"].to_list(),
        xlim=(-0.8, 22.8),
        ylim=(-13, 21),
        ylabel="Dimming relative to the\nfilter average (%)",
        xlabel="All 23 exposures in time order, labeled by filter",
    )
    style(ax)
    ax.legend(
        ncol=3,
        loc="lower left",
        fontsize=9.1,
        frameon=False,
        borderpad=0.08,
        handletextpad=0.4,
        columnspacing=1.2,
    )


def field(ax):
    """North-up sky view of the actual calibrated 2023 detector. Display only."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates

    from archive import DEC, RA
    from decam import ROOT

    d = json.loads((ROOT / "1194211.json").read_text())
    with fits.open(ROOT / (d["md5"] + ".fits.fz")) as h:
        ext = h[d["hdu"]]
        wcs = WCS(ext.header)
        x, y = np.meshgrid(np.linspace(-40, 40, 600), np.linspace(-19, 19, 285))
        col, row = wcs.all_world2pix(RA - x / (3600 * np.cos(np.deg2rad(DEC))), DEC + y / 3600, 0)
        img = map_coordinates(ext.data.astype(float), [row, col], order=1)
    sky = np.median(img)
    noise = 1.4826 * np.median(abs(img - sky))
    ax.imshow(
        np.arcsinh((img - sky) / (2 * noise)),
        extent=(-40, 40, -19, 19),
        origin="lower",
        vmin=-0.5,
        vmax=4,
        cmap="gray",
        interpolation="bilinear",
    )
    marker = "#5bffdc"
    for r in (-1, 1):
        ax.plot([r * 2, r * 4.3], [0, 0], color=marker, lw=1.6)
        ax.plot([0, 0], [r * 2, r * 4.3], color=marker, lw=1.6)
    ax.text(
        1,
        6,
        "J0952−3827",
        ha="center",
        color=marker,
        size=10,
        weight="bold",
        bbox=dict(facecolor="#081d32", alpha=0.78, pad=2, lw=0),
    )
    ax.plot([25, 35], [-15, -15], lw=1.8, color="white")
    ax.text(30, -13.5, "10″", ha="center", color="white", size=10)
    ax.text(-37, -15, "North up  ·  East left", size=9.5, color="white")
    ax.set_axis_off()
    PLOT["field"] = dict(
        id=d["id"],
        md5=d["md5"],
        hdu=d["hdu"],
        center_deg=[RA, DEC],
        width_arcsec=80,
        height_arcsec=38,
        stretch="asinh",
        utc_start=d["date"],
    )


def red(ax):
    """Compare 2023 with every r exposure, including the nominal no-dip prediction."""
    from archive import NSC
    from rivals import draws, pulse

    q = pd.read_csv(P / "forced.csv")
    a = (
        q[q.star.eq(NSC) & q.ap.eq("seeing") & q.source.eq("instcal") & q.band.eq("r")]
        .sort_values("id")
        .copy()
    )
    assert len(a) == 7 and a.catalog.sum() == 5
    t, dt = a.t.to_numpy(), a.dt.to_numpy()
    old = a.catalog.to_numpy()
    w = a.error.to_numpy()[old] ** -2

    def norm(x):
        return 100 * x / np.average(x[..., old], axis=-1, weights=w)[..., None]

    x = np.arange(len(a))
    value = norm(a.flux.to_numpy())
    err = value * a.error.to_numpy() / a.flux.to_numpy()
    a["light_pct"], a["error_pct"] = value, err
    ax.axvspan(4.5, 6.5, color="#edf5f6", zorder=-2)
    ax.axhline(100, color=GREY, ls=(0, (3, 2)), lw=0.9)
    # Gray wings illustrate the per-night calibration stress test.
    a["stress_pct"] = np.hypot(err, 5 * np.median(value[old]) / 100)
    ax.errorbar(x - 0.28, value, yerr=a.stress_pct, fmt="none", ecolor="#bbc7d0", lw=4, zorder=1)
    ax.errorbar(x - 0.28, value, yerr=err, fmt="o", color=INK, capsize=2.2, ms=5, label="Image")
    models = json.loads((P / "ensembles.json").read_text())
    for label, offset, col, symbol, title in [
        ("clock", -0.075, TEAL, "D", "Changing"),
        ("local", 0.12, OCHRE, "s", "Steady"),
        ("other", 0.31, "#79519B", "^", "Long alias"),
    ]:
        flux = []
        for f in models:
            if f["name"] != label:
                continue
            for _, v, _ in draws(f):
                b = pulse(t, dt, v.T[:, :, None], f["shape"])
                flux.append(norm(1 - b))
        vals = np.vstack(flux)
        a[label + "_pct"], a[label + "_sd"] = vals.mean(0), vals.std(0)
        ax.errorbar(
            x + offset,
            vals.mean(0),
            yerr=vals.std(0),
            color=col,
            fmt=symbol,
            ms=4.8,
            capsize=2,
            lw=1.1,
            label=title,
        )
    ax.set(
        xlim=(-0.5, 6.5),
        ylim=(77, 113),
        xticks=x,
        xticklabels=["2017", "2017", "2018", "2018", "2018", "2023", "2026"],
        ylabel="Light in red filter (%)",
        xlabel="Exposure year   ·   Shading marks later images",
    )
    style(ax)
    ax.legend(
        ncol=4, loc="lower left", frameon=False, fontsize=8.9, handletextpad=0.18, columnspacing=0.8
    )
    PLOT["red"] = a[
        "id light_pct error_pct stress_pct clock_pct clock_sd local_pct local_sd other_pct other_sd".split()
    ].to_dict("records")


def la_silla(ax):
    # Keep exposure order. The sequence was nearly commensurate with the dips.
    obj = json.loads((P / "rats.json").read_bytes())
    q = pd.DataFrame(obj["photometry"]["sky_primary"]["table"])
    assert len(q) == 80 and q.keep.all()
    x = q.i.to_numpy()
    y = q.relative.to_numpy()
    e = q.err.to_numpy()
    tx = (q.t.to_numpy() - q.t.mean()) / 3600
    for i in x[q.pred > 0.08]:
        ax.axvspan(i - 0.48, i + 0.48, color="#ceeae6", alpha=0.9, lw=0, zorder=-2)
    ax.errorbar(
        x,
        y * 100,
        yerr=e * 100,
        color=INK,
        ecolor="#738496",
        fmt="o",
        ms=4,
        lw=1.1,
        capsize=1.6,
        zorder=4,
        label="La Silla",
    )
    for key, offset, color, marker, label in [
        ("clock", -0.27, TEAL, "D", "Changing"),
        ("local", 0.27, OCHRE, "s", "Steady"),
    ]:
        model = obj["forecast"][key]
        mean = np.array(model["mean"])
        trend = np.polyval(np.polyfit(tx, y + mean, 1, w=1 / e), tx)
        q[key + "_pct"] = 100 * (trend - mean)
        q[key + "_sd"] = 100 * np.array(model["sd"])
        ax.errorbar(
            x + offset,
            q[key + "_pct"],
            yerr=q[key + "_sd"],
            color=color,
            fmt=marker,
            ms=3.1,
            lw=1.0,
            elinewidth=1.05,
            alpha=0.9,
            zorder=3,
            label=label,
        )
    q["light_pct"] = 100 * y
    q["err_pct"] = 100 * e
    q["highlight"] = q.pred > 0.08
    PLOT["rats"] = q[
        "i light_pct err_pct highlight clock_pct clock_sd local_pct local_sd".split()
    ].to_dict("records")
    ax.set(
        xlim=(0.3, 80.7),
        ylim=(68, 121),
        xticks=[1, 5, 10, 15, 20, 24, 28, 32, 36, 42, 46, 50, 54, 58, 62, 66, 70, 75, 80],
        yticks=[70, 80, 90, 100, 110, 120],
        ylabel="Light (% of median)",
        xlabel="Exposure number   ·   24 March 2010   ·   RApid Temporal Survey",
    )
    style(ax)
    ax.legend(
        ncol=3, loc="lower left", frameon=False, fontsize=10, handletextpad=0.25, columnspacing=1.5
    )


def run():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.labelsize": 11.1,
            "axes.labelcolor": INK,
            "axes.labelpad": 8,
            "text.color": INK,
            "axes.unicode_minus": True,
        }
    )
    fig = plt.figure(figsize=(14, 18.25), facecolor=PAPER)
    fig.text(
        0.06,
        0.965,
        "A star fades every 6 minutes 22 seconds",
        fontsize=26,
        color=NAVY,
        weight="bold",
    )
    fig.text(
        0.061,
        0.941,
        "J0952−3827    /    Established dips    /    Probable white dwarf pair    /    One eclipse or two per orbit?",
        fontsize=13,
        color=GREY,
    )
    fig.add_artist(
        Line2D([0.06, 0.955], [0.923, 0.923], color=GRID, lw=1.25, transform=fig.transFigure)
    )
    header(fig, 0.061, 0.895, "A", "One possible orbit")
    header(fig, 0.552, 0.895, "B", "Gaia caught a brief loss of light")
    header(fig, 0.061, 0.461, "D", "The dips arrive early in Gaia")
    header(fig, 0.552, 0.461, "E", "DECam also saw the dips")
    orbit(fig.add_axes([0.055, 0.723, 0.419, 0.159]))
    folded(fig.add_axes([0.583, 0.739, 0.364, 0.131]))
    header(
        fig,
        0.061,
        0.675,
        "C",
        "The eight faintest exposures were all among the ten flagged by Gaia",
    )
    fig.text(
        0.087,
        0.654,
        "Green bands were chosen before measuring the star. Colored bars show the spread of each forecast.",
        fontsize=11.3,
        color=GREY,
    )
    la_silla(fig.add_axes([0.107, 0.517, 0.84, 0.12]))
    timing(fig.add_axes([0.107, 0.304, 0.356, 0.136]))
    ground(fig.add_axes([0.583, 0.304, 0.364, 0.136]))
    header(fig, 0.061, 0.246, "F", "Where the star was in April 2023")
    header(fig, 0.552, 0.246, "G", "A dip plus a color offset?")
    field(fig.add_axes([0.06, 0.09, 0.413, 0.141]))
    red(fig.add_axes([0.583, 0.095, 0.364, 0.131]))
    fig.add_artist(
        Line2D([0.06, 0.955], [0.051, 0.051], color=GRID, lw=1.25, transform=fig.transFigure)
    )
    fig.text(
        0.061,
        0.03,
        "The 2010 images favor a changing interval. Both possible orbits predict the same prominent dips.",
        color=NAVY,
        fontsize=12.2,
        weight="bold",
    )
    fig.text(
        0.061,
        0.0125,
        "DECam’s original 23 measurements give 95 ± 19% of the predicted signal. Gaia’s combined color test failed. TESS was inconclusive.",
        color=GREY,
        fontsize=10.25,
    )
    (P / "figure.json").write_text(json.dumps(PLOT, allow_nan=False, indent=2))
    fig.savefig(HERE / "eclipses.png", dpi=175)
    fig.savefig(P / "preview.png", dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    run()
