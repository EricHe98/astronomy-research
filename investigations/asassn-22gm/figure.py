"""Single evidence plate using only numerical products generated inside this study."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

from geometry import curve
from timing import phase

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

INK = "#122c41"
FADE = "#536777"
BLUE = "#17578b"
GREEN = "#007e76"
OCHRE = "#bc562a"
PALE = "#dce6eb"


def style(ax):
    ax.grid(axis="y", lw=0.65, color=PALE)
    ax.set_axisbelow(True)
    ax.tick_params(colors=FADE, labelsize=10, length=3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["bottom", "left"]:
        ax.spines[side].set_color("#a3b5c0")


def bins():
    # Only the archive exporter needs the extraction code and its cache.
    from rivals import load_data, wave
    from timing import CACHE, DAY
    from validation import FORECAST, joined, statistics

    v = load_data()
    m = FORECAST
    old = pd.read_csv(CACHE / "offsets.csv").query("clock=='VSX'").nlargest(1, "z").iloc[0]
    alt = dict(m, period=0.0289 * DAY)
    scale = statistics(joined(v), "sector")
    rows = []
    for s, a in v.items():
        rival = old.beta * wave(a, alt, old.phase * alt["period"])
        df = pd.DataFrame(
            dict(
                t=phase(a["t"], m),
                loss=a["y"],
                sector=s,
                day=a["day"] + 100 * s,
                wt=1 / a["e"] ** 2,
                pred=a["X"] * scale["amplitude"],
                vsx=rival,
            )
        )
        rows.append(df)
    z = pd.concat(rows, ignore_index=True)
    z["bin"] = np.floor(z.t / 45.0 + 0.5)

    def one(g):
        t = g.t.mean()
        p = g.wt / g.wt.sum()
        y = p @ g.loss
        errors = [1 / np.sqrt(g.wt.sum())]
        for key in ["sector", "day"]:
            a = (p * g.loss).groupby(g[key]).sum()
            b = p.groupby(g[key]).sum()
            errors.append(np.std((y - a) / (1 - b)) * np.sqrt(len(a) - 1))
        return dict(t=t, loss=y, err=max(errors), pred=p @ g.pred, vsx=p @ g.vsx, n=len(g))

    q = pd.DataFrame([one(g) for _, g in z.groupby("bin")])
    q.to_csv(CACHE / "binned.csv", index=False)
    return q


def spectral_panels(fig, data):
    ratio = 12.7 / 17.2
    fig.set_size_inches(14.1, 17.2)
    for ax in fig.axes:
        l, b, w, h = ax.get_position(original=True).bounds
        ax.set_position([l, 1 - (1 - b) * ratio, w, h * ratio])
    for caption in fig.texts:
        x, y = caption.get_position()
        caption.set_position((x, 1 - (1 - y) * ratio))
    fig.add_artist(
        Line2D([0.066, 0.952], [0.269, 0.269], color=PALE, transform=fig.transFigure, lw=1.1)
    )
    detail = data["shapes"]
    for left, label, date in [
        (0.078, "E   Helium on 5 September 2024", "60558"),
        (0.556, "F   The other night, 4 September", "60557"),
    ]:
        ax = fig.add_axes([left, 0.075, 0.394, 0.151])
        style(ax)
        ax.set_title(label, loc="left", fontsize=14, weight="bold", pad=13)
        ax.axhline(0, color=FADE, ls=":", lw=1)
        for name, color, ls, title in [
            ("ring", GREEN, "-", "Orbiting ring"),
            ("single_core", OCHRE, "--", "Broad line with absorption"),
        ]:
            ax.plot(
                detail["kms"], detail[name]["mean_percent"], color=color, lw=2.1, ls=ls, label=title
            )
        points = data[date]["helium"]
        x, y, e = np.array([[v["kms"], v["pct"], v["err"]] for v in points]).T
        ax.errorbar(
            x,
            y,
            yerr=e,
            fmt="o",
            color=BLUE,
            capsize=2.1,
            elinewidth=1.2,
            ms=5,
            markeredgecolor="white",
            markeredgewidth=0.55,
            zorder=5,
        )
        ax.set(
            xlim=(-1950, 1950),
            ylim=(-41, 55),
            xlabel="Speed along our line of sight (km/s)",
            xticks=[-1500, -1000, -500, 0, 500, 1000, 1500],
            yticks=[-40, -20, 0, 20, 40],
        )
        if date == "60558":
            ax.set_ylabel("Light above local continuum (%)")
        ax.legend(ncol=2, loc="upper center", frameon=False, fontsize=9.0, handlelength=2.1)
    fig.text(
        0.078,
        0.026,
        "Each point combines four helium lines. The curves fitted on 5 September carry over unchanged to 4 September.",
        color=INK,
        weight="bold",
        fontsize=11.3,
    )
    fig.text(
        0.078,
        0.010,
        "Both spectra cover nearly the same part of the orbit. They show the gas, but cannot track its motion around the binary.",
        color=FADE,
        fontsize=10.9,
    )


def render(record):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "lines.solid_capstyle": "round",
        }
    )
    fig = plt.figure(figsize=(14.1, 12.7), facecolor="white")
    fig.text(
        0.065,
        0.957,
        "ASASSN-22gm   /   OUTBURST AND DEEP ECLIPSES   /   PROBABLE HELIUM ACCRETION",
        fontsize=11.5,
        color=GREEN,
        weight="bold",
    )
    fig.text(0.065, 0.917, "What hides the light every 41½ minutes?", fontsize=25, weight="bold")
    fig.text(
        0.065,
        0.883,
        "A broad shadow fits the eclipse. Two nights of spectra also show fast-moving helium.",
        fontsize=14,
        color=FADE,
    )
    ax = fig.add_axes([0.078, 0.634, 0.527, 0.199])
    style(ax)
    ax.set_title(
        "A   Gaia resolved the eclipse edges", loc="left", fontsize=14, weight="bold", pad=13
    )
    data = [np.asarray(row) for row in record["af"]]
    t, y, e, group = data
    tx = np.linspace(-69, 94, 820)
    f = pd.DataFrame(record["geometry"])
    f = f[(f.limb == 0.35) & (f.floor == 0.03) & (f.omit == -1) & ~f.offset]

    def track(r):
        return curve(tx - r["shift"], r.r1, r.r2, r.b, r.frac, r.limb,
                     period=record["clock"]["period"])

    z = np.array([track(r) for _, r in f[f.ratio > 1.99].iterrows()])
    ax.axvspan(6.1, 33.1, color="#f1f4f6", zorder=0)
    ax.text(19.6, 0.795, "No AF\nsamples", ha="center", fontsize=9, color=FADE)
    ax.fill_between(tx, z.min(0), z.max(0), color=GREEN, alpha=0.23)
    ax.plot(tx, track(f.iloc[10]), c=GREEN, lw=2.4, label="Larger shadow")
    ax.plot(tx, track(f.iloc[1]), c=OCHRE, lw=2, ls="--", label="Equal radii")
    for i in range(5):
        ok = group == i
        ax.errorbar(
            t[ok],
            y[ok],
            yerr=np.hypot(e[ok], 0.03),
            fmt="o",
            ms=4.5,
            markeredgecolor="white",
            markeredgewidth=0.5,
            color=BLUE,
            elinewidth=0.95,
            capsize=1.5,
            alpha=0.86,
            zorder=5,
        )
    n = np.asarray(record["neighbor"], dtype=float)
    ax.scatter(
        phase(n[:, 0].ravel(), record["clock"]),
        n[:, 1].ravel(),
        s=12,
        marker="x",
        color="#76838c",
        linewidths=0.8,
        zorder=4,
    )
    ax.set(
        xlim=(-69, 94),
        ylim=(-0.045, 1.24),
        xlabel="Seconds from predicted mid-eclipse",
        ylabel="Fraction of normal light",
    )
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.annotate(
        "Outlying reading",
        xy=(-18.35, 0.58),
        xytext=(-18, 0.77),
        fontsize=9,
        ha="left",
        color=BLUE,
        arrowprops={"arrowstyle": "-", "color": BLUE, "lw": 0.8},
    )
    handles = [
        Line2D([], [], color=BLUE, lw=0, marker="o", ms=5, label="Target"),
        Line2D([], [], color="#76838c", lw=0, marker="x", ms=5, label="Neighbour"),
    ] + ax.get_legend_handles_labels()[0]
    ax.legend(
        handles=handles,
        ncol=4,
        loc="upper center",
        fontsize=9,
        frameon=False,
        handlelength=1.6,
        columnspacing=1.1,
    )
    dx = fig.add_axes([0.655, 0.628, 0.31, 0.209])
    dx.set_xlim(-1, 1)
    dx.set_ylim(-0.58, 0.58)
    dx.set_aspect("equal")
    dx.axis("off")
    fig.text(0.65, 0.849, "B   A possible view from Earth", fontsize=14, weight="bold")
    dx.add_patch(Circle((-0.03, -0.065), 0.432, fc="#153f54", ec=INK, lw=1.4))
    dx.add_patch(Circle((-0.03, 0.241), 0.112, fc="none", ec="white", ls="--", lw=1.65))
    dx.text(
        -0.03,
        -0.05,
        "Occulting\nbody",
        color="white",
        ha="center",
        va="center",
        fontsize=11.5,
        weight="bold",
    )
    dx.text(0.52, 0.39, "Hidden light\nsource", color=INK, ha="center", fontsize=10.5)
    dx.annotate(
        "",
        xy=(0.03, 0.31),
        xytext=(0.35, 0.395),
        arrowprops={"arrowstyle": "-", "color": GREEN, "lw": 1.4},
    )
    dx.add_patch(Circle((-0.77, 0.241), 0.112, fc="#6fc6c2", ec=GREEN, lw=1.3))
    dx.text(-0.735, 0.436, "Earlier", ha="center", color=GREEN, fontsize=10.5)
    dx.annotate(
        "",
        xy=(-0.21, 0.241),
        xytext=(-0.615, 0.241),
        arrowprops={"arrowstyle": "->", "color": GREEN, "lw": 1.8},
    )
    fig.text(
        0.802,
        0.62,
        "Illustration only. The size ratio and tilt\ncannot be measured separately.",
        ha="center",
        color=FADE,
        fontsize=10,
    )
    ax = fig.add_axes([0.078, 0.372, 0.527, 0.181])
    style(ax)
    ax.set_title(
        "C   Other Gaia detectors gave a mixed verdict",
        loc="left",
        fontsize=14,
        weight="bold",
        pad=13,
    )
    aux = pd.DataFrame(record["auxiliary"])
    aux = aux[(aux.k == 6) & aux.use]
    ax.axhline(0, c=FADE, lw=0.7)
    ax.plot(tx, track(f.iloc[10]), color=GREEN, lw=2.1)
    ax.plot(tx, track(f.iloc[1]), color=OCHRE, lw=1.8, ls="--")
    for detector, label, color, marker in [
        ("sm", "Sky Mapper", "#283751", "D"),
        ("bp", "Blue", "#147bc4", "o"),
        ("rp", "Red", "#ad4775", "^"),
    ]:
        v = aux[aux.band == detector]
        ax.errorbar(
            v.dt,
            v.y,
            yerr=v.err,
            fmt=marker,
            color=color,
            label=label,
            ms=6,
            capsize=2,
            elinewidth=1.2,
            markeredgecolor="white",
            markeredgewidth=0.65,
            zorder=4,
        )
    ax.set(
        xlim=(-69, 94),
        ylim=(-0.46, 1.4),
        xlabel="Seconds from predicted mid-eclipse",
        ylabel="Fraction of normal light",
    )
    ax.set_yticks([-0.25, 0, 0.25, 0.50, 0.75, 1])
    ax.legend(frameon=False, fontsize=9.5, loc="upper center", ncol=3)
    ax.annotate(
        "Too bright for either fit",
        xy=(20.81, 0.923),
        xytext=(-17, 0.86),
        fontsize=9,
        color=BLUE,
        arrowprops={"arrowstyle": "-", "color": BLUE, "lw": 0.8},
    )
    fig.text(0.65, 0.548, "The hardest test", fontsize=13, weight="bold")
    fig.text(
        0.65,
        0.512,
        "At 28 seconds after the midpoint, Gaia’s\nSky Mapper measured 37% of normal light.",
        va="top",
        color=INK,
        fontsize=11,
        linespacing=1.45,
    )
    fig.text(
        0.65,
        0.452,
        "The larger shadow predicted 33%.\nEqual radii predicted 69%.",
        va="top",
        color=GREEN,
        fontsize=11,
        linespacing=1.45,
    )
    fig.text(
        0.65,
        0.396,
        "On a different pass, a blue reading disagreed\nwith both fits. The cause is unknown.",
        va="top",
        color=FADE,
        fontsize=10.5,
        linespacing=1.45,
    )
    ax = fig.add_axes([0.078, 0.098, 0.871, 0.181])
    style(ax)
    ax.set_title(
        "D   TESS saw the dip at the predicted time", loc="left", fontsize=14, weight="bold", pad=13
    )
    z = pd.DataFrame(record["binned"])
    ax.axhline(0, lw=0.65, color=FADE)
    ax.errorbar(
        z.t,
        z.loss,
        yerr=z.err,
        fmt="o",
        ms=4.8,
        color=BLUE,
        markeredgewidth=0.6,
        markeredgecolor="white",
        elinewidth=1.1,
        capsize=2,
        label="TESS, 45-second bins",
        zorder=3,
    )
    ax.plot(z.t, z.pred, lw=2.6, color=GREEN, label="Gaia clock, fixed phase")
    ax.plot(z.t, z.vsx, lw=1.9, color=OCHRE, ls="--", label="VSX clock, best phase")
    ax.set(
        xlim=(-1255, 1255),
        xlabel="Seconds from predicted mid-eclipse",
        ylabel="Light lost (electrons/s)",
    )
    ax.set_xticks(np.arange(-1200, 1201, 300))
    ax.legend(frameon=False, fontsize=10, loc="upper left")
    ax.text(
        0.984,
        0.87,
        "36,656 measurements\n4 observing runs",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=10.5,
        color=FADE,
    )
    fig.text(
        0.078,
        0.027,
        "Each TESS exposure averages 200 seconds. That spreads a roughly 100-second eclipse across a wider, shallower dip.",
        fontsize=11,
        color=FADE,
    )
    spectral_panels(fig, record["spectra"])
    fig.savefig(Path(__file__).with_name("eclipse.png"), dpi=155)

    plt.close(fig)


if __name__ == "__main__":
    import json
    render(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
