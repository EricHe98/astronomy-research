"""Plot only bundled measurements. Run from any working directory."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.ndimage import gaussian_filter
import numpy as np
from forecast import REGION, bracket, speed
from velocity import profile
from patches import POLY, S
from geometry import distance, width, test
from verify import peaks, HERE

ink = "#172d42"
blue = "#1266a5"
rust = "#b44822"
green = "#09776b"
faint = "#dae3eb"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.edgecolor": "#a6b7c4",
        "xtick.color": ink,
        "ytick.color": ink,
        "legend.frameon": False,
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
    }
)


def title(ax, text):
    ax.set_title(text, loc="left", fontsize=13, pad=13, color=ink)


def picture(ax, im, j):
    good = np.isfinite(im)
    norm = gaussian_filter(good * 1.0, 2.4)
    f = gaussian_filter(np.where(good, im, 0), 2.4) / np.maximum(norm, 0.001)
    y, x = np.indices(f.shape) - 250
    f[(norm < 0.5) | (np.hypot(x, y) * S < 2.5)] = np.nan
    cm = plt.get_cmap("magma").copy()
    cm.set_bad("#384251")
    a = 250.5 * S
    ax.imshow(
        f * 1000, origin="lower", extent=(-a, a, -a, a), cmap=cm, vmin=-2.5, vmax=6.5
    )
    ax.plot(0, 0, "*", color="white", ms=9)
    for i in ([0, 1] if j == 0 else [2, 3, 4, 5]):
        vert = (np.array(POLY[i]) - [1092, 929]) * [1, -1] / 31.5
        ax.add_patch(Polygon(vert, facecolor="none", edgecolor="#72f6ff", lw=1.1))
        px, py = [
            (-4.2, 4.6),
            (-2.3, -5.55),
            (-3.6, 4.7),
            (-1.25, -5.95),
            (3.2, 4.25),
            (4.7, 0),
        ][i]
        ax.text(
            px, py, REGION[i], color="white", weight="bold", ha="center", va="center"
        )
    ax.set(xlim=(-7, 7), ylim=(-7, 7), xticks=[], yticks=[])
    ax.text(
        0.04,
        0.96,
        ["Sep 2011", "Nov–Dec 2011"][j],
        transform=ax.transAxes,
        color="white",
        va="top",
        weight="bold",
        fontsize=9,
    )
    ax.plot([4, 6], [-5.85, -5.85], color="white", lw=2)
    ax.text(5.0, -5.45, "2″", color="white", ha="center")
    ax.text(0.05, 0.05, "N ↑  E ←", color="white", transform=ax.transAxes, fontsize=9)


def main():
    data = np.load(HERE / "extracted.npz", allow_pickle=False)
    d, raw = distance(data)
    fig = plt.figure(figsize=(13, 9.1))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.074,
        right=0.968,
        bottom=0.115,
        top=0.836,
        hspace=0.54,
        wspace=0.25,
        height_ratios=[0.96, 1],
    )
    fig.text(
        0.073,
        0.946,
        "T Pyxidis   /   Light echoes and gas tell different stories",
        fontsize=21,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.074,
        0.905,
        "The published echo delays put all six patches behind the nova at Gaia’s distance. In N1, the brightest hydrogen is coming toward us.",
        fontsize=11.7,
    )
    sub = gs[0, 0].subgridspec(1, 2, wspace=0.028)
    a, b = [fig.add_subplot(sub[0, j]) for j in range(2)]
    title(a, "A   Where Hubble saw the echoes")
    for j, ax in enumerate([a, b]):
        picture(ax, data["echo"][j], j)
    a.text(
        0,
        -0.093,
        "F547M visit differences  ·  same stretch  ·  gray masks glare and spikes",
        fontsize=9,
        transform=a.transAxes,
    )
    ax = fig.add_subplot(gs[0, 1])
    title(ax, "B   Two directions in one northern patch")
    for k, style in enumerate(["-", "--"]):
        for l, (lab, col) in enumerate(
            zip(["Hβ", "[O III] 5007", "[O III] 4959"], [blue, rust, green])
        ):
            v = data[f"v{k}"][l]
            p, s = profile(v, data[f"target{k}"][l, 0], l)
            ax.plot(
                v,
                s / p[0][1],
                style,
                color=col,
                lw=2.1 if not k else 1.35,
                label=lab if not k else None,
            )
    ax.axvline(0, color=ink, alpha=0.4, lw=1)
    ax.axvspan(speed(d)[0], speed(d)[0] + 106, color="#e5bc57", alpha=0.28, zorder=-1)
    ax.text(
        302,
        1.15,
        "Echo if coasting",
        ha="center",
        weight="bold",
        fontsize=9,
        color="#8e5b0c",
    )
    ax.set(
        xlim=(-720, 800),
        ylim=(-0.24, 1.32),
        ylabel="Fraction of each line’s peak",
        xlabel="Barycentric velocity  (km/s)     → receding",
    )
    ax.legend(loc="upper left", fontsize=9, handlelength=1.6, labelspacing=0.4)
    ax.text(
        0.99,
        0.03,
        "Jan 1 solid   /   Jan 9 dashed",
        ha="right",
        va="bottom",
        transform=ax.transAxes,
        fontsize=8.5,
    )
    ax = fig.add_subplot(gs[1, 0])
    title(ax, "C   Bright hydrogen misses the nearby forecast")
    xx = np.arange(6)
    u = np.array(
        [peaks(data[f"v{k}"][0], data[f"target{k}"][0])[:, 0] for k in range(2)]
    )
    for dd, dx, col, lab, m in [
        (d, -0.22, rust, "2.60 kpc", "D"),
        (4800, 0.22, green, "4.80 kpc", "s"),
    ]:
        lo, hi = bracket(dd)
        ax.vlines(xx + dx, lo, hi + 106, lw=5, color=col, alpha=0.32)
        ax.plot(xx + dx, speed(dd) + 90, m, color=col, ms=5, label=lab)
    ax.errorbar(
        xx,
        u.mean(0),
        yerr=60,
        color=blue,
        fmt="o",
        ms=6,
        lw=1.7,
        capsize=3,
        label="Hβ ± working scale",
    )
    ax.axhline(0, lw=0.9, color=ink, ls=":")
    ax.set(
        xticks=xx,
        xticklabels=REGION,
        ylabel="Barycentric velocity  (km/s)",
        ylim=(-285, 745),
    )
    ax.legend(
        ncol=3, loc="upper left", fontsize=9, handletextpad=0.2, columnspacing=1.25
    )
    ax.text(
        0,
        -0.18,
        "Forecast bars vary age, delay, radius and systemic speed (0 to +106 km/s).",
        transform=ax.transAxes,
        fontsize=9,
    )
    ax = fig.add_subplot(gs[1, 1])
    title(ax, "D   How far from a flat ring?")
    ds = np.arange(2100, 5201, 20)
    ax.axvspan(2180, 3515, alpha=0.09, color=blue)
    ax.plot(
        ds / 1000,
        [width(z) for z in ds],
        lw=2.6,
        color=ink,
        label="Published delays and fixed centres",
    )
    ax.plot(
        ds / 1000,
        [test(z, 0.2) for z in ds],
        lw=2.0,
        color=rust,
        ls="--",
        label="Lower bound with delay ranges and 0.2″ shifts",
    )
    for dd, col, lab in [(d, blue, "Gaia*"), (raw, blue, "Raw"), (4800, green, "Ring")]:
        ax.vlines(dd / 1000, 0, width(dd), color=col, ls=":", lw=1.5)
        ax.plot(dd / 1000, width(dd), "o", ms=6, color=col)
        ax.annotate(
            lab,
            (dd / 1000, width(dd)),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            fontsize=9,
            weight="bold",
            color=col,
        )
    ax.set(
        xlim=(2.1, 5.2),
        ylim=(-0.4, 22.7),
        xlabel="Assumed distance  (kpc)",
        ylabel="Required half-opening angle  (degrees)",
    )
    ax.legend(loc="upper left", fontsize=9, labelspacing=0.35)
    fig.text(
        0.074,
        0.028,
        "* Gaia DR4 with its tentative bias removed. Shading in D spans a distance stress test. D assumes one delay per patch and allows every tilt through the nova.",
        fontsize=9.4,
    )
    fig.savefig(HERE / "echo.png", dpi=170, metadata={"Software": "astronomy-research"})
    plt.close(fig)


if __name__ == "__main__":
    main()
