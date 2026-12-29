"""Redraw the registered profiles, observed field and signed contrasts offline."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap
from scipy.ndimage import map_coordinates

from native import direct
from register import AXIS, CROSS, DX, LABEL, XY
from verify import BANDS, measure, rms, shape_range

INK = "#122d44"
BLUE = "#006fa6"
RED = "#bc4513"
GREY = "#657988"
COL = [BLUE, RED]
plt.rcParams.update(
    {
        "font.size": 10.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.edgecolor": "#bcc8d0",
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def field(ax, image):
    ramp = LinearSegmentedColormap.from_list(
        "sky", ["#071927", "#143c54", "#3e7991", "#a1ced4", "#ffdeb0", "#fffbe9"]
    )
    ax.imshow(
        image,
        extent=[
            -20.031,
            -20.031 + 0.062 * image.shape[1],
            -5.031,
            -5.031 + 0.062 * image.shape[0],
        ],
        origin="lower",
        norm=AsinhNorm(4, vmin=1.2, vmax=240),
        cmap=ramp,
        interpolation="bilinear",
    )
    ax.axis("off")
    ax.text(
        0.018,
        0.91,
        "A    HH 211    /    Webb  ·  4.70 µm    /    28 August 2022",
        color="white",
        weight="bold",
        transform=ax.transAxes,
        va="center",
    )
    for i in [3, 4, 5, 6, 7, 8, 9, 10]:
        x, y = XY[i] @ np.stack([AXIS, CROSS]).T
        main = i in (7, 8)
        color = "#ffd092" if main else "white"
        pos = {3: -5.4, 4: -1.9, 5: 1.8, 6: 19.2, 7: 13.8, 8: 23.3, 9: 27.4, 10: 31.5}[
            i
        ]
        ax.annotate(
            "K" + LABEL[i] if i < 7 else LABEL[i],
            (x, y - 0.7),
            xytext=(pos, -1.4 if i < 7 else -2.2),
            color=color,
            fontsize=11 if main else 9,
            weight="bold" if main else "normal",
            ha="center",
            va="center",
            arrowprops={"arrowstyle": "-", "color": color, "lw": 0.9},
        )
    for name, (u, v) in zip(["E", "N"], np.stack([AXIS, CROSS]).T):
        origin = np.array([-17, 1.0])
        ax.annotate(
            "",
            origin + np.array([u, v]) * 2.35,
            origin,
            arrowprops={"arrowstyle": "->", "color": "white", "lw": 1.3},
        )
        ax.text(
            *(origin + np.array([u, v]) * 2.9),
            name,
            color="white",
            ha="center",
            va="center",
            fontsize=9,
        )
    ax.plot([-17, -17 + 1000 / 321], [-3.36] * 2, color="white", lw=2.4)
    ax.text(-13.3, -3.36, "1,000 au", color="white", va="center", fontsize=9)
    ax.annotate(
        "Southeast jet",
        xy=(11, 6.5),
        xytext=(1.8, 6.5),
        va="center",
        color="white",
        arrowprops={"arrowstyle": "->", "color": "white"},
    )


def profiles(ax, images, fit, b, color):
    # Show equal transverse slices, referenced only to the outer shock BS3.
    # Unit-peak spatial profiles are illustrative. Fits use the entire 2D stamps.
    v, u = np.mgrid[-0.7:0.7001:0.025, -1:1.151:0.01]
    pos = u[..., None] * AXIS + v[..., None] * CROSS
    for j in [0, 1]:
        z = images[7, j]
        co = (pos + j * fit[8, 0, :2]) / DX[b] + len(z) // 2
        trace = map_coordinates(z, co.transpose(2, 0, 1)[::-1], order=3).mean(0)
        ax.plot(
            u[0],
            trace / trace.max(),
            c=[GREY, color][j],
            lw=[1.8, 2.3][j],
            ls=["--", "-"][j],
            label=["2022  ·  no relative shift", "2025  ·  aligned on BS3"][j],
        )
    ax.set(
        xlim=(-1, 1.15),
        ylim=(0, 1.16),
        xlabel="Distance along jet from BS4 reference (arcsec)",
        ylabel="BS4 brightness / peak",
    )
    ax.legend(frameon=False, loc="upper left", fontsize=9, handlelength=2)
    ax.set_xticks(np.arange(-1, 1.1, 0.5))


def contrasts(ax, data, results):
    ax.axvline(0, color=INK, lw=1.2, ls="--")
    ax.text(0, 2.44, "Equal speeds", ha="center", fontsize=9)
    for k, b in enumerate(BANDS):
        _, gap, _, err, _, ctrl = results[k]
        y = 1.8 - k * 0.95
        lo, hi = shape_range(data["images" + b][7:9], b)
        ax.plot(
            [lo * 1000, hi * 1000], [y + 0.22] * 2, color=COL[k], lw=1.8, marker="|"
        )
        ax.errorbar(
            gap[0] * 1000,
            y,
            xerr=rms(ctrl[0]) * 1000,
            fmt="none",
            color=COL[k],
            alpha=0.62,
            lw=1.3,
            capsize=4,
        )
        ax.errorbar(
            gap[0] * 1000, y, xerr=err * 1000, fmt="o", color=COL[k], lw=4, ms=8
        )
        pairs = direct([data["early" + b], data["late" + b]], b)
        g = (pairs[:, 0, :2] - pairs[:, 1, :2]) @ AXIS * 1000
        ax.scatter(
            g,
            y - 0.23 + np.linspace(-0.07, 0.07, len(g)),
            c=COL[k],
            alpha=0.68,
            marker="|",
            s=35,
        )
    source = results[0][4]
    ax.errorbar(
        1000 * (115 - 34) / source,
        -0.1,
        xerr=1000 * np.hypot(9, 13) / source,
        fmt="D",
        color=GREY,
        capsize=3,
    )
    ax.set(
        xlim=(-25, 195),
        ylim=(-0.57, 2.72),
        xlabel="Closing distance along jet (milliarcseconds)",
    )
    ax.set_yticks([1.8, 0.85, -0.1], ["2.12 µm", "4.70 µm", "Earlier¹"])
    ax.set_xticks([0, 50, 100, 150])
    ax.text(
        0.02,
        -0.32,
        "Upper brackets span shapes. Thick / thin bars use tight / broad pairs.\nTicks show detector pairs. ¹ Earlier speeds over 2.41 years.",
        transform=ax.transAxes,
        fontsize=9,
        color=GREY,
        va="top",
    )


def individual(ax, data, results):
    ax.axhline(0, color=GREY, lw=1, ls="--")
    for k, b in enumerate(BANDS):
        ties = data["ties" + b]
        sigma = np.std((ties[:, 5:7] - ties[:, :2]) @ AXIS)
        # Order by position along the sky axis. Knot 5 is beyond BS4.
        order = 3 + np.argsort(XY[3:] @ AXIS)
        z = results[k][0][order, 0, :2] @ AXIS
        ax.errorbar(
            np.arange(len(z)) + (k - 0.5) * 0.25,
            1000 * z,
            yerr=1000 * sigma,
            color=COL[k],
            fmt=["o", "s"][k],
            ms=5,
            capsize=3,
            label=["2.12 µm", "4.70 µm"][k],
        )
    ax.set_xticks(range(8), ["K" + LABEL[i] if i < 7 else LABEL[i] for i in order])
    ax.set(xlim=(-0.65, 7.6), ylim=(-156, 265), ylabel="Axial shift (milliarcseconds)")
    ax.legend(ncol=2, loc="upper left", frameon=False, fontsize=9)
    ax.axvspan(2.56, 5.44, color="#e6eff1", zorder=-3)
    ax.text(
        0.02,
        -0.32,
        "Bars show field scatter only. The two bands disagree on absolute\nmotion at the bows. Knot 5 misses the historical speed in both.",
        transform=ax.transAxes,
        fontsize=9,
        color=GREY,
        va="top",
    )


if __name__ == "__main__":
    with np.load("stamps.npz") as data:
        fig = plt.figure(figsize=(12.6, 11), facecolor="white")
        fig.text(
            0.063,
            0.961,
            "HH 211   /   One shock appears to be gaining on the next",
            fontsize=19,
            weight="bold",
        )
        fig.text(
            0.064,
            0.927,
            "Probable  ·  Two hydrogen bands show a narrowing gap in projection. Individual speeds depend on image alignment.",
            fontsize=11,
        )
        top = fig.add_axes([0.062, 0.627, 0.903, 0.28])
        field(top, data["field"])
        results = [measure(data, b) for b in BANDS]
        for k, (b, letter) in enumerate(zip(BANDS, ["B", "C"])):
            ax = fig.add_axes([0.085 + k * 0.477, 0.394, 0.39, 0.172])
            ax.set_title(
                letter
                + "    "
                + ["2.12 µm   /   primary", "4.70 µm   /   held out"][k],
                loc="left",
                pad=10,
            )
            profiles(ax, data["images" + b], results[k][0], b, COL[k])
        ax = fig.add_axes([0.085, 0.107, 0.39, 0.165])
        ax.set_title("D    How much did the gap close?", loc="left", pad=10)
        contrasts(ax, data, results)
        ax = fig.add_axes([0.562, 0.107, 0.39, 0.165])
        ax.set_title("E    The individual motions disagree", loc="left", pad=10)
        individual(ax, data, results)
        fig.savefig("shocks.png", dpi=190)
