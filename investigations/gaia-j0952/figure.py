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
    fig = plt.figure(figsize=(14, 10.35), facecolor=PAPER)
    fig.text(
        0.06,
        0.938,
        "A star fades every 6 minutes 22 seconds",
        fontsize=26,
        color=NAVY,
        weight="bold",
    )
    fig.text(
        0.061,
        0.896,
        "J0952−3827    /    Established dips    /    Probable white dwarf pair    /    One eclipse or two per orbit?",
        fontsize=13,
        color=GREY,
    )
    fig.add_artist(
        Line2D([0.06, 0.955], [0.868, 0.868], color=GRID, lw=1.25, transform=fig.transFigure)
    )
    header(fig, 0.061, 0.817, "A", "One possible orbit")
    header(fig, 0.552, 0.817, "B", "Gaia caught a brief loss of light")
    header(fig, 0.061, 0.442, "C", "The dips arrive early in Gaia")
    header(fig, 0.552, 0.442, "D", "A second telescope saw the dips")
    orbit(fig.add_axes([0.055, 0.513, 0.419, 0.279]))
    folded(fig.add_axes([0.583, 0.548, 0.364, 0.232]))
    timing(fig.add_axes([0.107, 0.164, 0.356, 0.239]))
    ground(fig.add_axes([0.583, 0.164, 0.364, 0.239]))
    fig.add_artist(
        Line2D([0.06, 0.955], [0.085, 0.085], color=GRID, lw=1.25, transform=fig.transFigure)
    )
    fig.text(
        0.061,
        0.048,
        "DECam in Chile measured 95 ± 19% of the predicted signal. It cannot establish orbital decay on its own.",
        color=NAVY,
        fontsize=12.2,
        weight="bold",
    )
    fig.text(
        0.061,
        0.019,
        "Gaia’s combined test with color data failed. TESS was too noisy to decide. The stars’ masses and the cause of the timing change remain uncertain.",
        color=GREY,
        fontsize=10.25,
    )
    (P / "figure.json").write_text(json.dumps(PLOT, allow_nan=False, indent=2))
    fig.savefig(HERE / "eclipses.png", dpi=175)
    fig.savefig(P / "preview.png", dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    run()
