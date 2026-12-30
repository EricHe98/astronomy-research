"""Rebuild the comparison from the released visit tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from pathlib import Path
import numpy as np
from forecast import stellar
from velocities import remove, offsets, wave, SHORT, CIRC, LONG, nights, season
from sky import read, plate, profile, track, decor, relative, fit
from challenge import control

ink = "#172f46"
blue = "#1668a5"
rust = "#b74e23"
green = "#067561"
gray = "#617186"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.edgecolor": "#b3c3ce",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
        "legend.frameon": False,
        "legend.fontsize": 9.4,
        "axes.labelpad": 5,
    }
)


def title(ax, letter, label):
    ax.set_title(
        letter + "   " + label,
        loc="left",
        fontsize=13.5,
        fontweight="bold",
        color=ink,
        pad=13,
    )
    ax.grid(color="#e6ecef", linewidth=0.75)


def outline(ax):
    title(ax, "A", "Two proposed paths around the giant")
    ax.set_aspect("equal", adjustable="box")
    ax.add_patch(Circle((0, 0), 4.37, color="#ffe4c4", zorder=1.5))
    ax.text(
        0,
        0,
        "Red giant",
        ha="center",
        va="center",
        fontsize=10,
        color="#83451c",
        weight="bold",
    )
    t = np.array([53122.9, 53529.0, 53855.2])
    for m, i, node, a, c, ls, label in [
        (SHORT, 146, 337, 6.3, rust, "-", "Eccentric"),
        (CIRC, 138, 347, 7.1, blue, "--", "Circular"),
    ]:
        tt = np.linspace(m[1], m[1] + m[0], 400)
        x, y = relative(tt, m, i, node)
        ax.plot(a * x, a * y, ls, color=c, lw=2.1, label=label)
        x, y = relative(t, m, i, node)
        ax.scatter(a * x, a * y, s=33, edgecolor=c, facecolor="white", lw=1.4, zorder=3)
    pa = np.deg2rad([188, 356, 211])
    r = np.array([7, 8, 6])
    x, y = r * np.sin(pa), r * np.cos(pa)
    ax.scatter(x, y, marker="x", color=ink, lw=2.1, s=55, zorder=4)
    for a, b, year, dd in zip(
        x, y, ["2004", "2005", "2006"], [(8, -3), (7, -2), (13, 1)]
    ):
        ax.annotate(
            year,
            (a, b),
            xytext=dd,
            textcoords="offset points",
            size=8.5,
            bbox=dict(facecolor="white", ec="none", pad=0.6),
        )
    ax.text(0.03, 0.965, "N ↑   E ←", va="top", transform=ax.transAxes, size=9)
    ax.text(
        0.032,
        0.055,
        "×  Infrared feature\n○  Predicted place",
        va="bottom",
        transform=ax.transAxes,
        size=8.6,
    )
    ax.set(
        xlim=(12, -12),
        ylim=(-9.3, 9.4),
        xlabel="East offset (milliarcseconds)",
        ylabel="North offset (milliarcseconds)",
    )
    ax.legend(loc="upper right", handlelength=1.6, borderpad=0.1)


def rv(ax):
    title(ax, "B", "The velocity signal partly returns")
    d = nights("chcyg")
    t, y, err = stellar()
    ax.axhline(0, color=gray, lw=1.4, linestyle=":", label="Long orbit alone")
    ax.plot([-5, 4], [-5, 4], lw=2, color=rust, label="Full eccentric prediction")
    for j, (T, V, A, label) in enumerate(
        [
            (d.hjd.values, d.rv.values, offsets(d.obs.values), "ARAS"),
            (t, y, np.ones((len(t), 1)), "Gaia spectra"),
        ]
    ):
        x = remove(A, wave(T, *SHORT))
        v = remove(A, V - wave(T, *LONG))
        if j == 0:
            recent = d.obs.values == "JRF"
            ax.scatter(
                x[~recent],
                v[~recent],
                s=17,
                alpha=0.57,
                color=ink,
                label="ARAS 2013–20",
            )
            ax.scatter(
                x[recent],
                v[recent],
                s=32,
                marker="s",
                facecolor="none",
                edgecolor=ink,
                lw=1.1,
                label="ARAS 2025–26",
            )
        else:
            ax.errorbar(
                x,
                v,
                yerr=err,
                fmt="D",
                markersize=4.9,
                color=green,
                ecolor=green,
                mec="white",
                mew=0.5,
                label=label,
            )
    ax.set(
        xlabel="Predicted two-year component (km/s)",
        ylabel="Measured after long orbit (km/s)",
        xlim=(-5, 4),
        ylim=(-14, 9),
    )
    ax.legend(
        loc="lower right",
        ncol=1,
        borderpad=0.4,
        labelspacing=0.32,
        fontsize=8.8,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.96,
    )


def sky(ax, d):
    title(ax, "C", "The expected sky motion is too large")
    H = plate(d)
    b, L = profile(d, H, SHORT, 0)

    def project(y):
        return L @ remove(np.linalg.solve(L, H), np.linalg.solve(L, y))

    x = project(track(d, SHORT) * b[5])
    y = project(d.al.values)
    u = np.array([-2, 2])
    ax.plot(u, u, color=rust, lw=2, label="Full eccentric prediction")
    ax.axhline(0, color=gray, lw=1.5, ls=":", label="No short orbit")
    ax.scatter(x, y, color=ink, s=25, alpha=0.72, edgecolor="white", lw=0.4)
    ax.set(
        xlim=(-2, 2),
        ylim=(-2.4, 2.5),
        xlabel="Predicted shift along scan (milliarcseconds)",
        ylabel="Measured shift (milliarcseconds)",
    )
    ax.text(0.965, 0.06, f"{len(d)} Gaia visits", ha="right", transform=ax.transAxes)
    ax.legend(loc="upper left", borderpad=0.15)


def scale(ax, d):
    title(ax, "D", "How much of the predicted wobble?")
    s = control()
    ax.axvline(0, color=gray, ls=":", lw=1.2)
    ax.axvline(1, color=ink, ls="--", lw=1.2)
    H = plate(d)
    z = profile(d, H, CIRC, 0)[0]
    yr = season(d.t.values)
    for no, (m, c, name) in enumerate(
        [(SHORT, rust, "Eccentric"), (CIRC, blue, "Circular")]
    ):
        vals = []
        for j in np.unique(yr):
            e = d[yr != j]
            b = fit(e, plate(e), m, None, decor(e, z[2:5]), True)[0]
            vals.append(b[-1] / b[4])
        v = profile(d, H, m, None)[0][-2]
        se = np.std(vals) * np.sqrt(len(vals) - 1)
        y = 1 - no
        ax.errorbar(v, y, xerr=se, fmt="o", elinewidth=2.3, capsize=4, color=c, ms=7)
        ax.text(
            -0.34,
            y + 0.31,
            name + "       " + f"{v:.2f} ± {se:.2f}",
            color=c,
            fontsize=10,
            weight="bold",
        )
        for k in (0, 1):
            x = s[:, 3 + 2 * no + k]
            ax.scatter(
                x,
                y - 0.28 + np.linspace(-0.11, 0.11, len(x)),
                s=14,
                color=gray if k == 0 else green,
                alpha=0.67,
                lw=0,
            )
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set(
        xlim=(-0.39, 1.34),
        ylim=(-0.9, 1.54),
        xlabel="Fitted scale   ·   1 = full predicted motion",
    )
    handles = [
        Line2D([], [], ls="", marker="o", ms=5, color=c, label=l)
        for c, l in [(gray, "32 other giants"), (green, "After adding the orbit")]
    ]
    ax.legend(handles=handles, loc="lower center", ncol=2, borderpad=0.2)


def main():
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.6))
    fig.subplots_adjust(
        left=0.09, right=0.966, top=0.854, bottom=0.107, hspace=0.38, wspace=0.27
    )
    fig.text(
        0.06,
        0.946,
        "CH Cygni   /   Does the two-year rhythm come from a hidden star?",
        weight="bold",
        fontsize=20,
    )
    fig.text(
        0.061,
        0.908,
        "Gaia challenges two proposed orbits. A companion seen nearly edge-on remains possible.",
        fontsize=12.4,
        color=gray,
    )
    d = read()
    outline(axes[0, 0])
    rv(axes[0, 1])
    sky(axes[1, 0], d)
    scale(axes[1, 1], d)
    fig.text(
        0.06,
        0.023,
        "B and C remove the same background terms from data and predictions. D gives errors from dropping whole years. Both tests share visits.",
        fontsize=9,
        color=gray,
    )
    fig.savefig("wobble.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
