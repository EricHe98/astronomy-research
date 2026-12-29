"""Evidence figure from the same compact arrays as the numerical replay."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from archive import HERE, FILE
from verify import spatial_test
from ground import (
    decode,
    coefficients,
    P,
    EP,
    template,
    pred,
    between,
    test,
    center,
    alias,
)
from forced import measurement
from profiles import mapcurve, coverage25

INK = "#163249"
BLUE = "#156DA5"
RED = "#BC4E2B"
TEAL = "#00776E"
GRAY = "#5B6975"
PAPER = "#FFFFFF"


def title(ax, s):
    ax.set_title(s, loc="left", fontsize=13, color=INK, pad=12, weight="bold")


def axes(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DCE5E9", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#9FADB5")


def maps(fig, spec, ar):
    ims = []
    for s in (108, 109):
        img = spatial_test(ar, s)[0][1]
        ims.append(img)
    a, b, c = spec.subgridspec(1, 3, width_ratios=[1, 1, 0.045], wspace=0.10)
    lim = max(np.max(abs(x)) for x in ims)
    for j, (s, sub, img) in enumerate(zip((108, 109), (a, b), ims)):
        ax = fig.add_subplot(sub)
        art = ax.imshow(
            img,
            origin="lower",
            cmap="RdBu_r",
            vmin=-lim,
            vmax=lim,
            interpolation="nearest",
        )
        title(ax, ["B   September  ·  camera 2", "October  ·  camera 1"][j])
        x, y = ar[f"xy{s}"][:3].T
        ax.scatter(x[1:], y[1:], s=48, marker="x", c=INK, linewidths=1.4)
        ax.scatter(
            x[:1],
            y[:1],
            s=150,
            marker="o",
            edgecolors=INK,
            facecolors="none",
            linewidths=1.6,
        )
        ax.plot([0.35, 1.35], [0.35, 0.35], color=INK, lw=2.4)
        ax.text(1.7, 0.35, "21″", fontsize=10, va="center")
        ax.set(xlim=(-0.5, 10.5), ylim=(-0.5, 10.5), xticks=[], yticks=[])
        ax.set_xlabel(["○  White dwarf", "×  Neighbors"][j])
    cb = fig.colorbar(art, cax=fig.add_subplot(c))
    cb.set_label("Signed 11.37 h signal  (e⁻/s per pixel)")


def phase_axes(ax):
    axes(ax)
    ax.axhline(0, lw=1.1, c=GRAY, ls="--")
    ax.axvline(0, lw=0.85, c="#9FABBA", ls=":")
    ax.set(xlim=(-0.5, 0.5), xticks=[-0.5, -0.25, 0, 0.25, 0.5])
    ax.set_xlabel("Cycles from the September prediction")


def folded(ax, ar, fits):
    phase_axes(ax)
    title(ax, "A   The pattern repeats on a different camera")
    for s, fit, color, marker in zip((108, 109), fits, (BLUE, RED), ("o", "s")):
        d = ar[f"lc{s}"]
        ph, v, e, n = mapcurve(d).T
        phase = np.linspace(-0.5, 0.5, 601)
        x = pred(EP[1] + P[1] * phase / 24, fit)
        c, _ = coefficients(d)
        ax.plot(phase, x * np.hypot(c[0], c[6]), c=color, lw=1.8)
        ax.errorbar(
            ph,
            v,
            e,
            fmt=marker,
            ms=4.6,
            color=color,
            mec="white",
            mew=0.6,
            capsize=2,
            label={108: "Sep · sector 108", 109: "Oct · sector 109"}[s],
        )
    ax.set(ylabel="TESS flux change  (% of each median)", ylim=(-37, 35))
    ax.legend(loc="lower left", ncols=1, fontsize=9)
    ax.text(
        0.02,
        0.96,
        "Camera calibration changes the apparent depth",
        transform=ax.transAxes,
        va="top",
        fontsize=9,
        color=GRAY,
    )


def palomar(ax, rows, y, sec, fit, refscale):
    phase_axes(ax)
    t, night, band = rows.T[:3]
    k = between(t, sec) & np.isfinite(y)
    t, b, z = t[k], band[k], y[k]
    fixed = pred(t, fit)
    n, nn, scale, err = test(rows, y, fit, sec, False)[:4]
    v = center(z - scale * fixed, b) + scale * fixed
    phase = ((t - EP[1]) * 24 / P[1] + 0.5) % 1 - 0.5
    tx = np.linspace(-0.5, 0.5, 600)
    x = pred(EP[1] + tx * P[1] / 24, fit)
    label = {
        108: "C   September  ·  PSF",
        109: "D   October  ·  PSF",
        110: "E   Nov–Dec  ·  forced",
    }[sec]
    title(ax, label)
    if sec == 110:
        m, s = refscale
        ax.plot(tx, m * x, ls=":", color=RED, lw=1.8, label="October strength")
        ax.fill_between(
            tx, m * x - s * abs(x), m * x + s * abs(x), color=RED, alpha=0.09
        )
    ax.fill_between(
        tx, scale * x - err * abs(x), scale * x + err * abs(x), color=TEAL, alpha=0.15
    )
    ax.plot(tx, x * scale, color=TEAL, lw=2, label="Fixed TESS shape")
    for j, color, m, name in [
        (1, BLUE, "o", "g"),
        (2, RED, "s", "r"),
        (3, "#6C5092", "^", "i"),
    ]:
        q = b == j
        ax.scatter(
            phase[q],
            v[q],
            color=color,
            marker=m,
            s=30,
            ec="white",
            lw=0.55,
            zorder=5,
            label=name,
        )
    ax.set_ylim(-73, 73)
    handles, labels = ax.get_legend_handles_labels()
    if sec == 108:
        ax.set_ylabel("Palomar change  (% of reference)")
        ax.legend(
            handles,
            labels,
            loc="upper left",
            ncols=4,
            fontsize=9,
            columnspacing=0.65,
            handletextpad=0.2,
        )
    elif sec == 110:
        ax.legend(
            handles[:2],
            labels[:2],
            loc="upper left",
            ncols=2,
            fontsize=8.6,
            columnspacing=0.8,
            handletextpad=0.4,
        )
    else:
        ax.text(
            0.04,
            0.95,
            "Same period and phase origin",
            va="top",
            transform=ax.transAxes,
            fontsize=9,
            color=GRAY,
        )
    ax.text(
        0.97,
        0.036,
        f"{int(n)} frames · {int(nn)} nights",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        color=GRAY,
        fontsize=9,
    )
    return scale, err


def sampling(ax, rows, y, fits):
    title(ax, "F   A second peak can come from observing only at night")
    axes(ax)
    p, obs, sim, res = alias(rows, y, fits)
    for z, color, ls, name in [
        (obs, INK, "-", "Palomar PSF · both months"),
        (sim, RED, "--", "Only the 11.37 h shape at those times"),
        (res, TEAL, "-", "After subtracting that shape"),
    ]:
        ax.plot(p, z, color=color, ls=ls, lw=1.5, label=name)
    for lo, hi, offset in ((7.5, 7.8, 0.12), (11.0, 11.7, 0.13)):
        j = np.argmax(obs * ((p >= lo) & (p < hi)))
        ax.text(
            p[j] + offset,
            max(obs[j], sim[j]) + 0.015,
            f"{p[j]:.2f} h",
            size=10,
            weight="bold",
        )
    ax.set(
        xlim=(6, 14),
        ylim=(0, 1.08),
        xlabel="Trial period (hours)",
        ylabel="Fraction of variance explained",
    )
    ax.legend(loc="upper left", fontsize=9)


def gaps(ax):
    axes(ax)
    title(ax, "G   Two periods predict the same four dips in 2025")
    start, end, clocks, dist = coverage25()
    for i, (a, b) in enumerate(zip(start[:7], end[:7])):
        y = 3 - int(a // 24)
        ax.plot(
            [a % 24, b % 24],
            [y, y],
            color="#A5B9C6",
            lw=14,
            solid_capstyle="butt",
            alpha=0.8,
        )
    for i, (c, m, col, name) in enumerate(
        zip(clocks, ["o", "D"], [BLUE, RED], ["7.64 h", "11.46 h"])
    ):
        q = c[(c >= 0) & (c < 96)]
        ax.scatter(
            q % 24,
            3 - np.floor(q / 24) + (0.105 if i == 0 else -0.105),
            marker=m,
            s=42,
            color=col,
            edgecolors="white",
            linewidths=0.6,
            zorder=5,
            label=name,
        )
    ax.set(
        xlim=(0, 24),
        ylim=(-0.64, 3.97),
        xticks=np.arange(0, 25, 4),
        yticks=[0, 1, 2, 3],
        yticklabels=["Nov 1", "Oct 31", "Oct 30", "Oct 29"],
        xlabel="Hours within each day (barycentric)",
    )
    line = Line2D([0], [0], lw=9, c="#A5B9C6")
    handles, lab = ax.get_legend_handles_labels()
    ax.legend(
        [line, *handles],
        ["Coverage", *lab],
        loc="upper right",
        ncols=3,
        fontsize=9,
        columnspacing=1.15,
        handletextpad=0.4,
    )
    ax.text(
        0.99,
        0.015,
        "Illustrative centers · first dip at published phase ≈0.6",
        ha="right",
        va="bottom",
        fontsize=9,
        transform=ax.transAxes,
        color=GRAY,
    )


def draw():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.frameon": False,
            "axes.labelpad": 7,
            "figure.facecolor": PAPER,
        }
    )
    with np.load(FILE) as ar:
        fig = plt.figure(figsize=(15.6, 12.4))
        fig.text(
            0.061,
            0.961,
            "A fading 11.37-hour rhythm in the light of a dead star",
            weight="bold",
            size=22,
        )
        fig.text(
            0.061,
            0.925,
            "ZTF J0328−1219    /    The shape measured in space also appeared at Palomar in September and October 2026. The later forecast failed.",
            size=13,
            color=GRAY,
        )
        grid = fig.add_gridspec(
            3,
            6,
            left=0.065,
            right=0.945,
            top=0.87,
            bottom=0.08,
            wspace=0.68,
            hspace=0.51,
            height_ratios=[1.12, 1, 1.02],
        )
        fits = [template(ar[f"lc{s}"]) for s in (108, 109)]
        folded(fig.add_subplot(grid[0, :3]), ar, fits)
        maps(fig, grid[0, 3:], ar)
        a = ar["forced"]
        y = measurement(a)
        rows = ar["fields"]
        cat = decode(rows, ar["phot"])[:, 0]
        for j, s in enumerate([108, 109]):
            palomar(
                fig.add_subplot(grid[1, 2 * j : 2 * j + 2]), rows, cat, s, fits[j], None
            )
        ref = test(a, y, fits[1], 109, False)[2:4]
        palomar(fig.add_subplot(grid[1, 4:]), a, y, 110, fits[1], ref)
        sampling(fig.add_subplot(grid[2, :3]), rows, cat, fits)
        gaps(fig.add_subplot(grid[2, 3:]))
        fig.text(
            0.065,
            0.014,
            "A  Two-day block errors.    B  Detector coordinates.    C–E  Individual ground readings. Bands show scale error only. E uses forced photometry for both curves.",
            size=10,
            color=GRAY,
        )
        fig.savefig(HERE / "debris.png", dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    draw()
