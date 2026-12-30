"""One figure from the same derived data as verify.py. No archive access."""

import json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from joint import Orbit, velocity, NAMES, RIVAL, ROOT, REF
from forecast import forecast
from checks import sensitivity
from light import reserved
from verify import phase_test, GRID

ink = "#142d43"
teal = "#006c73"
orange = "#ba4b20"
gray = "#546876"
purple = "#6946a1"


def panel(ax, s):
    ax.set_title(s, loc="left", weight="bold", pad=13, color=ink, fontsize=13)
    ax.set_axisbelow(True)
    ax.grid(color="#e0e8eb", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#87979e")


def ellipse(ax):
    panel(ax, "A   Wolf 1130   /   light on the sky")
    orbit = Orbit(0)
    ph = np.linspace(0, 2 * np.pi, 401)

    def draw(b, **kw):
        a = b.reshape(2, 2).T @ np.array([np.cos(ph), np.sin(ph)])
        ax.plot(*a, **kw)

    heavy = orbit.best(grid=np.array([RIVAL[0]]))
    draw(heavy["coef"], color=orange, ls="--", lw=2, label="1.24 solar masses")
    halves = orbit.d.mjd < REF
    for j, mask in enumerate([halves, ~halves]):
        o = Orbit(0, d=orbit.d[mask], rv=orbit.rv)
        draw(
            o.b[5:9],
            lw=1.35,
            color=gray,
            ls=[":", (0, (3, 2))][j],
            label="Early and late fits" if j == 0 else None,
        )
    draw(orbit.b[5:9], color=teal, lw=2.8, label="Gaia free ellipse")
    ax.plot(0, 0, color=ink, marker="+", ms=10)
    ax.set(
        xlabel="East (mas)",
        ylabel="North (mas)",
        xlim=(0.79, -0.79),
        ylim=(-0.78, 0.78),
        aspect="equal",
    )
    ax.xaxis.set_major_locator(MultipleLocator(0.4))
    ax.yaxis.set_major_locator(MultipleLocator(0.4))
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.185),
        ncol=2,
        columnspacing=1,
        fontsize=9,
    )


def speeds(ax):
    panel(ax, "B   Did Gaia predict the spectra?")
    f = forecast()
    t = np.linspace(0, 1, 600)
    v, err, d = velocity(0)
    y = f["prediction"][5] * np.cos(2 * np.pi * (t - f["prediction"][6]))
    ax.plot(t, -y, color=teal, lw=2.6, label="Sky prediction")
    ax.plot(t, y, color=orange, lw=1.6, ls="--", label="Reversed node")
    ax.errorbar(
        d.phase,
        d.dv - v[2],
        yerr=d.err,
        fmt="o",
        ms=4.5,
        elinewidth=1,
        color=ink,
        mec="white",
        mew=0.45,
        label=f"{len(d)} IGRINS spectra",
        zorder=5,
    )
    ax.plot(
        t,
        v[0] * np.cos(2 * np.pi * (t - v[1])),
        lw=1.3,
        c=ink,
        ls=":",
        label="Velocity fit",
    )
    ax.set(
        xlim=(0, 1),
        ylim=(-151, 151),
        xlabel="Fraction of the 11.92-hour orbit",
        ylabel="Recession speed (km/s)",
    )
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.185),
        ncol=2,
        columnspacing=1,
        fontsize=9,
    )


def masses(ax):
    panel(ax, "C   Mass depends on the orbit scale")
    for i, n in enumerate(NAMES):
        modes, _, _, b = sensitivity(i)
        m = modes["joint"][0]
        ax.plot(b[2:], [i] * 2, lw=1.25, c=teal)
        ax.plot(b[:2], [i] * 2, lw=6, c=teal, solid_capstyle="round")
        ax.scatter(m, i, s=65, facecolor="white", edgecolor=teal, linewidth=2, zorder=4)
        ax.scatter(
            modes["attenuation"][0], i + 0.18, marker="|", s=135, c=purple, lw=2.5
        )
        other = [RIVAL[i]] if i != 3 else [0.64, 1.03]
        ax.scatter(other, [i - 0.18] * len(other), s=38, marker="D", color=orange)
    ax.set(
        yticks=range(4),
        yticklabels=NAMES,
        ylim=(3.48, -0.56),
        xlim=(0.38, 1.32),
        xlabel="White dwarf mass (solar masses)",
    )
    ax.grid(axis="y", visible=False)
    handles = [
        Line2D(
            [],
            [],
            lw=3,
            c=teal,
            marker="o",
            mfc="white",
            mew=1.5,
            label="Joint fit and ranges",
        ),
        Line2D([], [], lw=0, c=orange, marker="D", label="Published"),
        Line2D(
            [],
            [],
            lw=0,
            c=purple,
            ms=11,
            mew=2,
            marker="|",
            label="18% attenuation test",
        ),
    ]
    ax.legend(
        handles=handles,
        ncol=2,
        columnspacing=1,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        fontsize=9,
    )


def phase(ax):
    panel(ax, "D   LHS 1817   /   timing of the two peaks")
    t, y, s, z = phase_test()
    dates = 2000 + (t - 51544.5) / 365.25
    h = reserved()
    ax.axhline(0, ls=":", c=gray, lw=1.4)
    ax.text(2015.6, 1.5, "Tides on the published clock", color=gray, fontsize=9)
    ax.errorbar(
        dates[:1],
        y[:1],
        yerr=3,
        c=ink,
        fmt="s",
        ms=7,
        capsize=3,
        label="MEarth (mean date)",
    )
    ax.errorbar(
        dates[1:3],
        y[1:3],
        yerr=3,
        c=teal,
        fmt="o",
        ms=8,
        capsize=3,
        label="TESS training",
    )
    ax.errorbar(
        dates[-1],
        y[-1],
        yerr=h["scatter"],
        c=teal,
        fmt="*",
        ms=15,
        capsize=4,
        label="TESS reserved",
    )
    for p, e, c, marker in zip(h["predictions"], s, [orange, purple], ["D", "^"]):
        ax.errorbar(
            dates[-1],
            p,
            yerr=e,
            c=c,
            fmt=marker,
            ms=8,
            mec=c,
            mfc="white",
            mew=1.5,
            capsize=4,
        )
    ax.text(
        dates[-1] + 0.32,
        h["predictions"][0],
        "Fixed",
        color=orange,
        va="center",
        weight="bold",
        fontsize=10,
    )
    ax.text(
        dates[-1] + 0.32,
        h["predictions"][1],
        "Drift",
        color=purple,
        va="center",
        weight="bold",
        fontsize=10,
    )
    ax.text(
        dates[-1] + 0.32,
        y[-1],
        f"{y[-1]:.1f}°",
        color=teal,
        va="center",
        weight="bold",
        fontsize=10,
    )
    ax.set(
        xticks=[2016, 2018, 2020, 2022, 2024],
        xlim=(2015.2, 2025.75),
        ylim=(-22, 35),
        ylabel="Twice-orbit phase lag (degrees)",
        xlabel="Year   ·   open symbols are forecasts",
    )
    ax.legend(
        ncol=2,
        fontsize=9,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        columnspacing=1,
    )


def source(ax):
    panel(ax, "E   What is varying?")
    d = json.loads((ROOT / "sector73.json").read_bytes())
    x, y, a, b = np.array(d["image"]).T
    grid = np.full((13, 13), np.nan)
    grid[y.astype(int), x.astype(int)] = a
    m = ax.imshow(
        grid,
        origin="lower",
        cmap="Blues",
        interpolation="nearest",
        vmin=min(0, a.min()),
        vmax=a.max(),
    )
    ax.grid(False)
    ax.set(
        xlim=(3.5, 10.5),
        ylim=(2.5, 9.5),
        xticks=[4, 6, 8, 10],
        yticks=[3, 5, 7, 9],
        xlabel="TESS column (cutout)",
        ylabel="Row",
    )
    for (u, v), mark, c, l in zip(
        d["pos"], ["+", "o"], ["#ffeb87", orange], ["LHS 1817", "Neighbor"]
    ):
        ax.plot(u, v, marker=mark, mec=c, mfc="none", mew=2, ms=13)
    ax.annotate(
        "LHS 1817",
        xy=d["pos"][0],
        xytext=(7.8, 4),
        ha="center",
        fontsize=9,
        weight="bold",
        color=ink,
        arrowprops=dict(arrowstyle="-", color=ink),
    )
    ax.annotate(
        "Neighbor",
        xy=d["pos"][1],
        xytext=(5.8, 8.5),
        ha="center",
        fontsize=9,
        weight="bold",
        color=orange,
        arrowprops=dict(arrowstyle="-", color=orange),
    )
    cb = ax.inset_axes([1.08, 0.1, 0.05, 0.8])
    ax.figure.colorbar(m, cax=cb, orientation="vertical", label="In-phase flux (e⁻/s)")
    cb.tick_params(labelsize=8)


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "text.color": ink,
            "xtick.color": gray,
            "ytick.color": gray,
            "axes.labelcolor": ink,
            "legend.frameon": False,
        }
    )
    f = plt.figure(figsize=(15.2, 9.5), facecolor="white")
    f.text(
        0.06,
        0.935,
        "How heavy are four nearby white dwarfs?",
        weight="bold",
        fontsize=24,
    )
    f.text(
        0.06,
        0.895,
        "Gaia traces the red stars’ motion. Spectra check the speed. In one system the brightness peaks move against the published clock.",
        fontsize=12,
        color=gray,
    )
    top = f.add_gridspec(
        1,
        3,
        left=0.064,
        right=0.97,
        top=0.817,
        bottom=0.525,
        width_ratios=[0.95, 1.2, 1.23],
        wspace=0.36,
    )
    for j, func in enumerate((ellipse, speeds, masses)):
        func(f.add_subplot(top[j]))
    bot = f.add_gridspec(
        1,
        2,
        left=0.09,
        right=0.948,
        top=0.35,
        bottom=0.106,
        width_ratios=[1.82, 1],
        wspace=0.17,
    )
    phase(f.add_subplot(bot[0]))
    source(f.add_subplot(bot[1]))
    f.savefig(ROOT / "orbit.png", dpi=165)
    plt.close(f)


if __name__ == "__main__":
    main()
