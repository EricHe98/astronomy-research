"""The signals and the failures. Plot only from the same evidence as verify.py."""

import matplotlib
import numpy as np
from astrometry import VP, forecast, luminosity, season_test
from clocks import published, quadratic
from geometry import EPOCH, plate, select, sky

matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK = "#142e44"
BLUE = "#16699d"
TEAL = "#007567"
RED = "#b94422"
GREY = "#5a6876"
GRID = "#dbe4e9"
GOLD = "#e8a245"


def title(ax, letter, label):
    ax.set_title(letter + "   " + label, loc="left", color=INK, pad=12, fontsize=12, weight="bold")


def key(ax, **kwargs):
    ax.legend(frameon=True, edgecolor="none", framealpha=0.94, fontsize=8.7, **kwargs)


def plot(d, v, z, q, e, path):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "axes.edgecolor": GRID,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.axisbelow": True,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.alpha": 0.60,
            "grid.linewidth": 0.75,
        }
    )
    fig = plt.figure(figsize=(15.6, 9.35), facecolor="white")
    fig.text(
        0.058,
        0.947,
        "What lights up CY Arietis’s outer orbit?",
        fontsize=23,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.058,
        0.908,
        "A luminous companion shifts the center of light during eclipses. A white dwarf bright enough to explain the shift should stand out in the ultraviolet.",
        fontsize=11.6,
        color=GREY,
    )
    gs = fig.add_gridspec(
        2,
        6,
        left=0.059,
        right=0.981,
        top=0.842,
        bottom=0.102,
        wspace=0.80,
        hspace=0.54,
        height_ratios=[0.95, 1.05],
    )
    A = fig.add_subplot(gs[0, :2])
    B = fig.add_subplot(gs[0, 2:4])
    C = fig.add_subplot(gs[0, 4:])
    D = fig.add_subplot(gs[1, :4])
    E = fig.add_subplot(gs[1, 4:])
    x = select(d["gaia"]["CY"][1])
    title(A, "A", "CY Ari · the view from Earth")
    # Sky orbit at two brightness levels. One focus at the center of mass.
    t = np.linspace(EPOCH, EPOCH + q[0], 600)
    east, north = [sky(np.c_[t, np.full_like(t, a)], q) for a in (90.0, 0.0)]
    A.plot(east, north, ls="--", lw=1.5, c=GREY, label="Inner pair’s orbit")
    for g, col, tag in [
        (96, BLUE, "Center of light at high flux"),
        (5, RED, "Center of light in eclipse"),
    ]:
        scale = 1 - z[3] / (1 + z[3]) * np.percentile(x[:, 10], 96) / np.percentile(x[:, 10], g)
        A.plot(east * scale, north * scale, c=col, lw=2, label=tag)
    A.scatter([0], [0], s=70, c=INK, marker="+", zorder=5)
    A.set(xlim=(4.35, -4.35), ylim=(-2.8, 2.8), xlabel="East  (mas)", ylabel="North  (mas)")
    A.set_aspect("equal", adjustable="box")
    key(A, loc="upper left", borderpad=0.15)
    A.text(0.025, 0.036, "+  System center of mass", transform=A.transAxes, color=GREY, fontsize=9)
    title(B, "B", "Does the shift repeat?")
    r = season_test(x, z, points=True)
    B.axhline(0, ls="--", lw=1.4, c=GREY, label="No extra light")
    limit = max(abs(r[:, 1] - r[:, 0])) * 1.08
    B.plot([-limit, limit], [-limit, limit], c=TEAL, lw=1.7, label="Moving light source")
    B.errorbar(
        r[:, 1] - r[:, 0],
        r[:, 1],
        yerr=x[:, 4],
        fmt="o",
        ms=4.5,
        c=BLUE,
        alpha=0.84,
        ecolor="#92b5c8",
        lw=1,
    )
    B.set(xlabel="Predicted shift along scan  (mas)", ylabel="Observed minus dark fit  (mas)")
    key(B, loc="upper left")
    B.text(
        0.965,
        0.04,
        "Each half-year left out in turn",
        ha="right",
        transform=B.transAxes,
        fontsize=8.9,
        color=GREY,
    )
    title(C, "C", "A bright white dwarf overpredicts UV")
    rows, wd = luminosity(x, z, d["aux"])
    dm = 10 - 5 * np.log10(q[7])
    f96 = d["aux"]["zp"] - 2.5 * np.log10(np.percentile(x[:, 10], 96))
    for j, grid in enumerate(d["aux"]["wd"].values()):
        t, g, n = np.array(grid).T
        C.plot(
            100 * 10 ** (-0.4 * (g + dm - f96)),
            n + dm + 2,
            ls="-" if j % 2 == 0 else ":",
            c=RED,
            alpha=0.75,
            lw=1.4,
            label="White dwarf models" if j == 0 else None,
        )
    top = d["aux"]["uv"]["nuv_mag"]
    C.axvspan(4.1, 6.1, alpha=0.10, color=TEAL)
    C.axvline(100 * v[-1], ls="--", lw=1.25, c=TEAL, label="Gaia fit  ≈5%")
    C.axhspan(top - 0.2, 20, alpha=0.11, color=BLUE)
    C.axhline(top, color=BLUE, lw=1.5)
    C.text(
        0.97,
        0.942,
        "GALEX permits this region",
        ha="right",
        va="top",
        color=BLUE,
        transform=C.transAxes,
        fontsize=9,
    )
    C.text(
        0.97,
        0.666,
        "All system UV assigned to companion",
        color=BLUE,
        ha="right",
        transform=C.transAxes,
        fontsize=8.3,
    )
    C.set(
        xlim=(0, 8),
        ylim=(13.9, 18.05),
        xlabel="Share of high-state G light  (%)",
        ylabel="NUV magnitude  (fainter ↑)",
    )
    key(C, loc="lower left")
    title(D, "D", "CY Ari · later eclipses move together, but the forecast overshoots")
    yr = lambda a: 2000 + (a - 51545.0) / 365.25
    u = np.linspace(58700, 60760, 440)
    h = np.array(d["times"]["CY"])
    band = published(u, np.array(d["prior"]["CY"]))
    low, mid, high = np.percentile(band, [2.5, 50, 97.5], axis=0)
    null, err = quadratic(u, h)
    D.axvspan(yr(h[-1, 0]), yr(u[-1]), color="#f3f7f8")
    D.plot(yr(u), mid / 60, color=BLUE, lw=2, label="Xiao et al. samples")
    D.fill_between(yr(u), low / 60, high / 60, color=BLUE, alpha=0.16)
    D.plot(yr(u), null / 60, color=GREY, ls="--", lw=1.6, label="Quadratic only")
    D.fill_between(yr(u), (null - err) / 60, (null + err) / 60, color=GREY, alpha=0.10)
    D.errorbar(
        yr(e[:, 0]),
        e[:, 3] / 60,
        yerr=e[:, 4] / 60,
        fmt="o",
        color=INK,
        mfc="white",
        mew=1.7,
        ms=6,
        lw=1.3,
        capsize=3,
        label="TESS sector midpoint",
        zorder=5,
    )
    for j, c, m, label in [(1, RED, "^", "Primary"), (2, TEAL, "v", "Secondary")]:
        D.scatter(yr(e[:, 0]), e[:, j] / 60, color=c, marker=m, s=28, label=label, zorder=6)
    D.axvline(yr(h[-1, 0]), color=GREY, lw=0.8)
    D.text(yr(h[-1, 0]) + 0.05, 19.3, "Later TESS sectors →", va="center", color=GREY, fontsize=9)
    D.set(
        xlim=(yr(u[0]), yr(u[-1])), ylim=(-15, 21), xlabel="Year", ylabel="Eclipse O−C  (minutes)"
    )
    key(D, loc="upper left", ncol=1)
    title(E, "E", "V Pup · a partial arc")
    x = select(d["gaia"]["VP"][1], True)
    pre = x[:, 0] < 57902.5
    loss, _, _, r = forecast(x, np.array(d["prior"]["VP"]))
    fixed = forecast(x, VP)[3]
    dx = (fixed[0] - fixed[1]) * x[:, 4]
    dy = fixed[0] * x[:, 4]
    alt = (r[0] - r[1:]) * x[:, 4]
    lo, hi = np.percentile(alt, [16, 84], axis=0)
    # Uncertainty in the extrapolated no-orbit plate is common to the axes.
    A0 = plate(x)
    var = np.linalg.inv((A0[pre] / x[pre, 4, None]).T @ (A0[pre] / x[pre, 4, None]))
    sy = np.sqrt(x[:, 4] ** 2 + np.sum((A0 @ var) * A0, axis=1))
    use = ~pre
    E.axhline(0, lw=1.3, ls="--", c=GREY, label="No orbit")
    ran = np.array([min(dx[use]) - 0.7, max(dx[use]) + 0.7])
    E.plot(ran, ran, lw=1.6, color=TEAL, label="14-year forecast")
    E.hlines(dy[use], lo[use], hi[use], color="#96b9c8", lw=1.1)
    E.errorbar(dx[use], dy[use], yerr=sy[use], fmt="o", ms=4, c=BLUE, ecolor="#96b9c8", lw=1.1)
    E.set(xlabel="Predicted departure  (mas)", ylabel="Observed departure  (mas)")
    key(E, loc="upper left")
    fig.text(
        0.059,
        0.022,
        "Gaia DR4  ·  TESS-SPOC  ·  GALEX AIS     |     B and E show individual Gaia scans. D uses the published linear clock. The 14-year curve is one of several viable explanations.",
        fontsize=9.7,
        color=GREY,
    )
    fig.savefig(path, dpi=174, facecolor="white")
    plt.close(fig)
