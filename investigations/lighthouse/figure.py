"""Draw the actual reserve field and all of its competing forecasts."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from scipy.ndimage import gaussian_filter
import numpy as np
from archive import read, ROOT
from verify import pairs
from profiles import stack, apex, centers, brightness, Y, smooth, ANGLE, project

ink = "#162c46"
teal = "#007b75"
rust = "#bd4a1f"
blue = "#205299"
plt.rcParams.update(
    {
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.edgecolor": "#adc0ca",
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
        "legend.frameon": False,
        "legend.fontsize": 9,
        "axes.titlesize": 12,
        "axes.titlepad": 11,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.unicode_minus": True,
    }
)


def scene(ax, group, ridge, forecast=None):
    n, t = stack(group)
    img = (
        100000
        * gaussian_filter(n.sum(axis=-1).astype(float), 1.7)
        / gaussian_filter(t, 1.7).clip(min=10000)
    )
    ax.set_facecolor("#100e28")
    art = ax.imshow(
        img.T,
        cmap="magma",
        norm=PowerNorm(0.72, vmin=0.045, vmax=1.18),
        aspect="equal",
        extent=(0, 330, -90, 90),
        origin="lower",
    )
    ax.set(
        xlim=(0, 330),
        ylim=(-42, 76),
        xticks=np.arange(0, 331, 60),
        yticks=[-30, 0, 30, 60],
    )
    ax.set_ylabel("Across  (arcsec)")
    ax.plot(centers, ridge, lw=1.25, color="#73fcf0", dashes=(4, 2))
    ax.vlines([210, 240], -39, 73, color="white", alpha=0.72, lw=0.8, linestyles=":")
    ax.text(225, 65, "225″", ha="center", va="center", color="white", fontsize=9)
    if forecast is not None:
        ax.plot(centers, ridge + forecast, lw=1.5, color="#ffcf6e")
        ax.annotate(
            "Turning model",
            xy=(253, ridge[5] + forecast[5]),
            xytext=(279, 52),
            ha="center",
            color="#ffdf91",
            arrowprops=dict(arrowstyle="-", color="#ffdf91"),
        )
    else:
        ax.text(169, 53, "2014 ridge", color="#8affee", ha="center")
        ax.annotate(
            "",
            xy=(165, ridge[2] + 2),
            xytext=(168, 50),
            arrowprops=dict(arrowstyle="-", color="#8affee"),
        )
    ax.annotate(
        "Pulsar",
        xy=(2, 0),
        xytext=(12, -24),
        color="white",
        arrowprops=dict(arrowstyle="->", color="white"),
    )
    for z, label in zip(project(np.eye(2)), ["E", "N"]):
        origin = np.array([36, 43])
        ax.annotate(
            "",
            xy=origin + 20 * z,
            xytext=origin,
            arrowprops=dict(arrowstyle="-|>", color="white", lw=1),
        )
        ax.text(
            *(origin + 25 * z),
            label,
            color="white",
            fontsize=8,
            ha="center",
            va="center"
        )
    ax.plot([146, 206], [-25, -25], color="white", lw=1.3)
    ax.text(176, -20, "1 arcmin", ha="center", color="white", fontsize=8)
    return art


def shifts(ax, a, b):
    ax.grid(axis="y", color="#dfe7ed", lw=0.7)
    ax.set_axisbelow(True)
    ax.axhline(0, color=ink, lw=1.1)
    j = 1 + np.argmin(b["scores"][1:])
    for i, row in enumerate(b["pred"][1:], 1):
        ax.plot(
            centers,
            row,
            lw=0.95,
            alpha=0.58,
            color="#d48756",
            label="16 forecasts" if i == 1 else None,
        )
    ax.plot(centers, b["pred"][j], color=rust, lw=2.0, label="Closest fit")
    for s, dx, col, mark, tag in [
        (a, -2.8, blue, "o", "First test"),
        (b, 2.8, teal, "s", "Reserve"),
    ]:
        ax.errorbar(
            centers + dx,
            s["d"],
            np.sqrt(s["err"] ** 2 + 5),
            fmt=mark,
            color=col,
            ms=5,
            capsize=2.5,
            lw=1.35,
            label=tag,
        )
    ax.set(
        xlim=(91, 299),
        ylim=(-19, 49),
        xticks=centers,
        yticks=np.arange(-10, 41, 10),
        xlabel="Along the filament  (arcsec)",
        ylabel="Transverse shift  (arcsec)",
    )
    ax.legend(
        ncol=2,
        loc="upper left",
        columnspacing=1.2,
        handlelength=1.8,
        borderaxespad=0.25,
    )


def profile(ax, s):
    # Show the highest counting error in A. Normalize by the local smooth peak.
    j = 4
    pred = s["pred"][1 + np.argmin(s["scores"][1:]), j]
    f = smooth(brightness(s["n"], s["e"])[:, j], 3, axis=-1)
    peak = f[:, abs(Y) < 45].max(axis=1)
    ax.plot(Y, f[0] / peak[0], color=ink, lw=1.8, label="2014 profile")
    ax.plot(
        Y + pred, f[0] / peak[0], color=rust, lw=1.8, ls="--", label="Turning model"
    )
    n = s["n"][1, j]
    e = s["e"][1, j]
    bg = abs(Y) > 60
    z = n[bg].sum() / e[bg].sum()
    err2 = n[bg].sum() / e[bg].sum() ** 2
    bin5 = lambda a: a.reshape(-1, 5).sum(axis=1)
    ax.errorbar(
        bin5(Y) / 5,
        (bin5(n) / bin5(e) - z) / peak[1],
        np.sqrt(bin5(n) / bin5(e) ** 2 + err2) / peak[1],
        fmt="o",
        color=blue,
        ms=4.0,
        capsize=2,
        lw=1,
        label="2024 counts",
    )
    ax.axhline(0, lw=0.65, color="#9eabb5", zorder=-1)
    ax.set(
        xlim=(-48, 62), xlabel="Across the filament  (arcsec)", ylabel="Relative excess"
    )
    ax.legend(loc="upper left")


def draw():
    h = read()
    (_, _, _, _, a), (_, old, new, p, b) = pairs(h)
    fig = plt.figure(figsize=(14, 9.2))
    fig.text(
        0.056,
        0.94,
        "The Lighthouse pulsar  /  A bend that stayed in place",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.056,
        0.899,
        "Two disjoint Chandra comparisons • 1–7 keV • The turning models predict a sideways sweep of the bright ridge.",
        fontsize=12,
    )
    aa, bb = [fig.add_axes([0.057, y, 0.515, 0.293]) for y in [0.542, 0.161]]
    cc, dd = [fig.add_axes([0.651, y, 0.322, 0.293]) for y in [0.542, 0.161]]
    y = apex(b["n"][0], b["e"][0])
    j = 1 + np.argmin(b["scores"][1:])
    art = scene(aa, old, y)
    scene(bb, new, y, b["pred"][j])
    bb.set_xlabel("Along PA 301° from the pulsar  (arcsec)")
    shifts(cc, a, b)
    profile(dd, a)
    for ax, t in [
        (aa, "A    2014  ·  reserve reference, 4 visits"),
        (bb, "B    2025–26  ·  reserve comparison, 15 visits"),
        (cc, "C    Motion over a decade"),
        (dd, "D    First test  ·  widest error at 225″"),
    ]:
        ax.set_title(t, loc="left")
    cax = fig.add_axes([0.059, 0.076, 0.19, 0.011])
    cb = fig.colorbar(
        art,
        cax=cax,
        orientation="horizontal",
        ticks=[0.05, 0.25, 0.5, 0.75, 1.0, 1.18],
        extend="both",
    )
    cb.ax.tick_params(labelsize=8, length=2)
    fig.text(
        0.265,
        0.073,
        "Counts per square arcsecond per 100 ks • 1.7″ smoothing",
        fontsize=9,
    )
    fig.text(
        0.057,
        0.018,
        "The cyan guide is the early ridge in both images. Model curves join strip centers. C includes pointing and shape allowances. D shows 5″ bins with counting errors.",
        fontsize=9,
        color="#465c71",
    )
    fig.savefig(ROOT / "ridge.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
