"""The primary fast test and the independently checked slower wave."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from verify import load, maps, transfer, collapsed, HERE
from ground import F25, fit, restore, scan, WINDOWS
from spatial import project_maps, ARC, T0
from calibrate import OLD
from locate import anchors
from waves import byyear, leaveout, profile, baseline, SEASONS

INK = "#102d41"
MUTED = "#496375"
BLUE = "#1166a0"
ORANGE = "#bf4613"
GREEN = "#03776e"
BORDER = "#d3dfe4"
YEARS = ["2018–19", "2020–21", "2023", "2024–26"]
COLORS = [BLUE, "#576ca1", "#937349", ORANGE]


def panel(ax, n, title):
    ax.text(
        0,
        1.075,
        n,
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold",
        color="white",
        ha="left",
        va="center",
        bbox=dict(boxstyle="round,pad=.24", fc=INK, ec="none"),
    )
    ax.text(
        0.086,
        1.075,
        title,
        transform=ax.transAxes,
        fontsize=13,
        fontweight="bold",
        va="center",
    )
    ax.grid(axis="y", color=BORDER, lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.spines[["right", "top"]].set_visible(False)


def sky(ax, d):
    panel(ax, "A", "Which star varies?")
    ax.grid(False)
    ax.set_facecolor("#0b2131")
    a = np.linspace(-108, 108, 91)
    x, y = np.meshgrid(a, a)
    coord = np.c_[x.ravel(), y.ravel()] / ARC
    Z = []
    for k in [6, 4, 5]:
        part = maps(d, SEASONS[0] + SEASONS[1], k)
        z = np.linalg.norm(project_maps(part, coord, [k])[0], axis=0).reshape(x.shape)
        Z.append(z / z.max())
    ax.imshow(
        Z[0],
        origin="lower",
        extent=(-109.2, 109.2, -109.2, 109.2),
        cmap="magma",
        vmin=0,
        vmax=1.1,
        interpolation="bilinear",
        aspect="equal",
    )
    for z, (e, n), label, pos in zip(
        Z[1:], anchors(), ["15664", "15785"], [(46, 65), (12, -81)]
    ):
        ax.contour(x, y, z, levels=[0.76, 0.94], colors=["#49f3d5"], linewidths=1.25)
        ax.plot(e, n, "+", ms=8, mew=1, color="white")
        ax.annotate(
            label,
            (e, n),
            xytext=pos,
            ha="center",
            color="white",
            fontsize=10,
            arrowprops=dict(arrowstyle="-", color="white", lw=0.9),
        )
    ax.annotate(
        "Giant",
        (0, 0),
        xytext=(-47, 9),
        color="white",
        fontsize=11,
        arrowprops=dict(arrowstyle="-", color="white"),
    )
    ax.text(-98, -98, "N ↑  E ←", color="white", ha="right", fontsize=9)
    ax.set(
        xlim=(105, -105),
        ylim=(-105, 105),
        xlabel="East offset (arcsec)",
        ylabel="North offset (arcsec)",
        xticks=[90, 45, 0, -45, -90],
        yticks=[-90, -45, 0, 45, 90],
    )
    ax.text(
        0.5,
        -0.256,
        "31½ h amplitude  •  mint contours trace two eclipsing neighbours",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def phase_bins(a):
    z = profile(a)
    # Subtract camera, slow orbit and nearby eclipsers. Keep both quadratures.
    u = z["X"][:, :-2]
    b = np.linalg.lstsq(z["X"], z["y"], rcond=1e-9)[0]
    y = (z["y"] - u @ b[:-2]) / z["w"]
    p = ((z["t"] - T0) * F25) % 1
    vals = []
    for k in np.unique(z["cycle"]):
        j = z["cycle"] == k
        weights = z["w"][j] ** 2
        s = (p[j] * 14).astype(int)
        acc = np.bincount(s, weights, minlength=14)
        vals.append(
            np.bincount(s, y[j] * weights, minlength=14)
            / np.where(acc > 0, acc, np.nan)
        )
    return (
        (np.arange(14) + 0.5) / 14,
        np.nanmean(vals, axis=0),
        np.nanstd(vals, axis=0, ddof=1) / np.sqrt(np.isfinite(vals).sum(0)),
        z["b"],
    )


def folded(ax, years):
    panel(ax, "B", "The 31½-hour wave")
    t = np.linspace(0, 1, 500)
    for j in [0, -1]:
        x, y, err, b = phase_bins(years[j])
        ax.plot(
            t,
            b[0] * np.cos(2 * np.pi * t) + b[1] * np.sin(2 * np.pi * t),
            color=COLORS[j],
            lw=1.9,
        )
        ax.errorbar(
            x,
            y,
            yerr=err,
            fmt="o" if j == 0 else "s",
            ms=4.2,
            capsize=2,
            color=COLORS[j],
            label=YEARS[j],
        )
    ax.set(
        xlim=(0, 1),
        ylim=(-4.25, 5.15),
        xlabel="Fraction of a cycle",
        ylabel="TESS variation (matched e⁻/s)",
    )
    ax.legend(frameon=False, ncol=2, loc="upper center", fontsize=9)
    ax.text(
        0.5,
        -0.256,
        "Outside the large monthly event  •  bars use sectors",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def frequency(ax, years):
    panel(ax, "C", "Could the rhythm have shifted?")
    u = np.linspace(-0.007, 0.007, 301)
    for j in range(4):
        a = profile(years[j])
        z = scan(a, F25 + u)[0]
        ax.plot(u * 1e3, z, lw=1.9, color=COLORS[j], label=YEARS[j])
    ax.axvline(0, color=INK, ls=":", alpha=0.6)
    ax.set(
        xlim=(-6, 6),
        ylim=(0, 3.6),
        xlabel="Offset from 0.762049 cycles/day (×10⁻³)",
        ylabel="TESS amplitude (matched e⁻/s)",
    )
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    ax.text(
        0.5,
        -0.256,
        "Each point refits both amplitude and phase",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def history(ax, years):
    panel(ax, "D", "A smaller wave in space")
    for i, a in enumerate(years):
        z = profile(a)
        sd = leaveout(a)[1]
        dep = np.median(baseline(a)[:, 2])
        ax.errorbar(
            i, z["amp"], yerr=sd, fmt="o", ms=7, color=COLORS[i], capsize=4, zorder=5
        )
        ax.text(
            i,
            z["amp"] + sd + 0.14,
            f"{z['amp']:.2f}",
            color=COLORS[i],
            ha="center",
            fontsize=10,
            fontweight="bold",
        )
        if i == 0:
            ref = z["amp"] / dep
    pred = [ref * np.median(baseline(a)[:, 2]) for a in years]
    ax.plot(range(4), pred, "--", lw=1.5, color=MUTED)
    ax.text(
        1.63,
        3.26,
        "If both signals faded together",
        ha="center",
        fontsize=9,
        color=MUTED,
    )
    ax.set(
        xlim=(-0.38, 3.38),
        ylim=(-0.22, 3.92),
        ylabel="TESS amplitude (matched e⁻/s)",
        xticks=range(4),
        xticklabels=YEARS,
    )
    ax.tick_params(axis="x", labelsize=9)
    ax.text(
        0.5,
        -0.19,
        "Bars omit one sector at a time",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def ground_history(ax, d):
    panel(ax, "E", "A second telescope checks")
    for k, j in enumerate([0, 5]):
        curve = restore(d, j)
        for i, w in enumerate(WINDOWS):
            z = fit(curve, w)
            ax.errorbar(
                i - 0.07 + 0.14 * k,
                z["amp"],
                yerr=z["sd"],
                fmt=["o", "s"][k],
                color=[GREEN, MUTED][k],
                mfc=[GREEN, "white"][k],
                capsize=3,
                ms=6,
                label=["Sky Patrol", "Difference images"][k] if i == 0 else None,
            )
    ax.set(
        xlim=(-0.48, 3.48),
        ylim=(-0.01, 0.255),
        ylabel="ASAS-SN g amplitude (mJy)",
        xticks=range(4),
        xticklabels=["2018–20", "2020–22", "2022–24", "2024–26"],
    )
    ax.tick_params(axis="x", labelsize=9)
    ax.legend(
        loc="upper center",
        frameon=False,
        ncol=2,
        columnspacing=0.65,
        handletextpad=0.3,
        fontsize=9,
    )
    ax.text(
        0.5,
        -0.19,
        "Same ground images  •  bars group whole orbits",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def missing(ax, d):
    panel(ax, "F", "The separate 3.43-hour test")
    for j in [0, 1]:
        x = np.array([0.0, 1.0]) - 0.1 + 0.2 * j
        y = transfer(d, j, "fast")[:2, 0]
        inj = transfer(d, j, "test")[1, :, 0]
        q = collapsed(d, OLD[j])[1][1]
        ax.vlines(x, 0, q, color=BORDER, lw=12)
        ax.scatter(x, y, s=48, c=COLORS[j], marker="o", zorder=4)
        ax.scatter(
            x,
            inj,
            s=65,
            marker="D",
            facecolors="white",
            edgecolors=COLORS[j],
            lw=1.7,
            zorder=4,
        )
    ax.set(
        xticks=[0, 1],
        xticklabels=["7.006/day", "14.012/day"],
        xlim=(-0.48, 1.48),
        ylim=(-0.006, 0.238),
        ylabel="TESS amplitude (matched e⁻/s)",
    )
    ax.text(
        0.5,
        0.211,
        "◇  Injected at the published scale",
        ha="center",
        fontsize=9.5,
        color=INK,
    )
    ax.text(
        0.5, 0.043, "●  Measured at the giant", ha="center", fontsize=9.5, color=INK
    )
    ax.text(
        0.5,
        -0.19,
        "First two seasons  •  grey bars mark the 95th control percentile",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.edgecolor": "#98a9b4",
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.labelpad": 6,
        }
    )
    d = load("light.npz")
    years = byyear(d["hours"])
    fig, ax = plt.subplots(2, 3, figsize=(15.4, 9.9))
    fig.subplots_adjust(
        left=0.067, right=0.977, top=0.813, bottom=0.118, hspace=0.57, wspace=0.315
    )
    fig.text(
        0.054,
        0.936,
        "A blue supergiant’s 31½-hour wave faded while its 33-day heartbeat kept returning",
        fontsize=21,
        fontweight="bold",
    )
    fig.text(
        0.055,
        0.889,
        "MACHO 80.7443.1718    /    Large Magellanic Cloud     •     Two nearby rhythms could also interfere and weaken the wave we see.",
        fontsize=12,
        color=MUTED,
    )
    sky(ax[0, 0], d)
    folded(ax[0, 1], years)
    frequency(ax[0, 2], years)
    history(ax[1, 0], years)
    ground_history(ax[1, 1], d)
    missing(ax[1, 2], d)
    fig.text(
        0.056,
        0.024,
        "TESS uses the same spatial weighting each season. In F the open diamonds show artificial waves added to the original observations.",
        color=MUTED,
        fontsize=10,
    )
    fig.savefig(HERE / "waves.png", dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
