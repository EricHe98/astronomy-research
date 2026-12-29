"""Fixed-clock comparison. Draw with 'python figure.py' from the report directory."""

import matplotlib

matplotlib.use("Agg")
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

from obtain import read
from physics import predict, profile, scale
from pulse import T0, W, combine, fit
from testclock import analyze
from verify import GROUPS, packet

ink, muted, sea, red, gold, gray = (
    "#132e42",
    "#456074",
    "#006f77",
    "#b24625",
    "#b27400",
    "#dbe4e9",
)
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#96a8b5",
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.titleweight": "bold",
        "legend.frameon": False,
        "axes.titlepad": 10,
        "axes.titlesize": 12,
    }
)


def fold(z, templates):
    """Apply the identical no-pulse projection to both observations and physical models.
    Jackknife over half-sectors, refitting everything after each deletion.
    """
    bins = np.arange(-108, 109, 9)

    def stacked(skip=None):
        phase = []
        rows = []
        for s, (t, y, dt) in z.items():
            drop = [] if not skip or skip[0] != s else skip[1]
            signals = [y] + [predict(t, q, T0) for q in templates]
            parts = [fit((t, sig, dt), full=True, drop=drop)[2] for sig in signals]
            phase.extend([a[1] * W * 1440 for a in parts[0]])
            rows.extend(
                [np.column_stack([a[3] for a in p]) for p in zip(*parts, strict=True)]
            )
        x, f = np.concatenate(phase), np.vstack(rows)
        i = np.digitize(x, bins)
        return np.array([f[i == j].mean(0) for j in range(1, len(bins))])

    stats = analyze(z)
    jack = np.array([stacked(b)[:, 0] for b in stats["blocks"]])
    return (
        (bins[1:] + bins[:-1]) / 2,
        stacked(),
        jack.std(0) * np.sqrt(len(jack) - 1),
        stats,
    )


def diagram(ax):
    ax.set_title("A    Why a crossing can add light", loc="left")
    ax.set_aspect("equal", adjustable="box", anchor="W")
    _, b, _, _ = scale()
    ax.axis("off")
    for r in np.linspace(1, 0.02, 60):
        ax.add_patch(Circle((0, 0), r, color=plt.cm.Blues(0.18 + 0.49 * r**2)))
    ax.plot([-0.76, 0.76], [b, b], lw=1, color=ink)
    ax.annotate("", (1.25, b), (-1.2, b), arrowprops={"arrowstyle": "->", "color": ink})
    ax.add_patch(Circle((0, b), 0.086, fc=ink, ec="white", lw=1.5, zorder=4))
    ax.text(0, -0.08, "HD 49798", ha="center", weight="bold")
    ax.text(0, -0.31, "45,000 K", ha="center", fontsize=9)
    ax.text(1.46, 0.7, "Compact star in front", weight="bold", va="center")
    ax.text(
        1.46,
        0.34,
        "Gravity bends extra light into view.\nThe small disk blocks less than it adds.",
        fontsize=9.3,
        va="center",
    )
    ax.text(1.46, -0.18, "Two X-ray width interpretations", weight="bold")
    ax.text(
        1.46,
        -0.59,
        "72 min   ·   WD +108, NS +128 ppm\n81 min   ·   WD +71 ppm in same fit",
        va="center",
        color=sea,
        linespacing=1.5,
    )
    ax.text(
        -1.08,
        -1.27,
        "Sky view   /   lens enlarged   /   values after fitting the same box",
        color=muted,
        fontsize=9,
    )
    ax.set(xlim=(-1.22, 5.06), ylim=(-1.37, 1.12))


def draw():
    data = packet()
    templates = [profile(), profile(12), profile(duration=4836/86400)]
    fig = plt.figure(figsize=(12.2, 9.3), facecolor="white")
    fig.text(
        0.068,
        0.953,
        "HD 49798   /   Did the compact star magnify its companion?",
        fontsize=19,
        weight="bold",
    )
    fig.text(
        0.068,
        0.917,
        "Inconclusive lensing    •    Both samples brighten. The reserved and combined signals miss their thresholds.",
        fontsize=11,
        color=muted,
    )
    grid = fig.add_gridspec(
        3,
        2,
        top=0.857,
        left=0.076,
        right=0.965,
        bottom=0.115,
        hspace=0.62,
        wspace=0.22,
        height_ratios=[1, 1.16, 1.03],
    )
    diagram(fig.add_subplot(grid[0, 0]))
    ax = fig.add_subplot(grid[0, 1])
    ax.set_title("B    The same test in four TESS sectors", loc="left")
    curves = read(data, GROUPS[-1])
    a = [analyze({s: curves[s]}) for s in curves]
    for j, keys in enumerate(GROUPS[:2]):
        v = fig.add_subplot(grid[1, j])
        x, f, e, stats = fold(read(data, keys), templates)
        a.append(stats)
        v.set_title(
            [
                "C    First 29 crossings   ·   sectors 6 and 7",
                "D    Reserved 30 crossings   ·   sectors 33 and 34",
            ][j],
            loc="left",
        )
        v.axvspan(-W * 720, W * 720, color="#eaf4f3")
        v.axhline(0, color=muted, lw=0.85)
        for sign in [-1, 1]:
            v.axvline(sign * W * 720, color=sea, ls=":", lw=1.15)
        v.plot(x, f[:, 3], ":", color=gold, lw=2.0)
        v.plot(x, f[:, 2], "--", color=red, lw=1.65)
        v.plot(x, f[:, 1], color=sea, lw=1.9)
        v.errorbar(
            x,
            f[:, 0],
            e,
            fmt="o",
            color=ink,
            mfc="white",
            ms=4.8,
            mew=1.25,
            elinewidth=1,
            capsize=2,
        )
        print(keys, "data extent", min(f[:, 0] - e), max(f[:, 0] + e))
        v.set(
            xlim=(-108, 108),
            ylim=(-250, 250),
            xticks=[-90, -60, -30, 0, 30, 60, 90],
            xlabel="Minutes from predicted center",
        )
        if j == 0:
            v.set_ylabel("Filtered light (ppm)")
    a.append(analyze(curves))
    ax.axvline(0, color=muted, lw=0.9)
    for tpl, sty, color in zip(templates, ["-", "--", ":"], [sea, red, gold], strict=True):
        pred = combine(
            [fit((t, predict(t, tpl, T0), dt)) for t, y, dt in curves.values()]
        )
        ax.axvline(pred, ls=sty, color=color, lw=1.7)
    for i, r in enumerate(a):
        y = 6 - i
        color = ink if i < 4 else sea if i == 4 else red
        ax.errorbar(
            r["amp"],
            y,
            xerr=r["noise"],
            color=color,
            fmt="o",
            ms=5,
            capsize=2.4,
            lw=1.6,
        )
        ax.text(
            475,
            y,
            f"{r['amp']:.0f} ± {r['noise']:.0f}",
            ha="right",
            va="center",
            fontsize=9,
            color=color,
        )
    ax.set(
        xlim=(-150, 490),
        ylim=(-0.6, 6.6),
        yticks=range(7),
        yticklabels=["All", "Reserved", "First", "S34", "S33", "S7", "S6"],
        xlabel="Brightening in parts per million (ppm)",
    )
    ax.tick_params(axis="y", length=0)
    ax = fig.add_subplot(grid[2, 0])
    ax.set_title("E    Could the same fit find a flash elsewhere?", loc="left")
    r = a[-1]
    phase = (r["phase"] + 0.5) % 1 - 0.5
    ax.axhline(0, color=muted, lw=0.85)
    ax.scatter(phase, r["null"], s=11, c=muted, lw=0)
    ax.errorbar([0], r["amp"], yerr=r["noise"], color=red, fmt="o", capsize=3)
    ax.text(0.048, 196, "+190 ± 60 ppm", color=red, weight="bold", fontsize=9.8)
    ax.text(-0.48, 195, "150 control phases", color=muted, fontsize=9.2)
    ax.set(
        xlim=(-0.5, 0.5),
        ylim=(-185, 285),
        xticks=[-0.5, -0.25, 0, 0.25, 0.5],
        xlabel="Orbital cycles from the foreground crossing",
        ylabel="Fitted amplitude (ppm)",
    )
    ax = fig.add_subplot(grid[2, 1])
    ax.set_title("F    Why later visits cannot confirm the flash", loc="left")
    ax.axis("off")
    for j, (s, tag) in enumerate(
        [(34, "on detector"), (61, "edge"), (87, "off detector")]
    ):
        v = ax.inset_axes([0.006 + 0.342 * j, 0.11, 0.28, 0.82])
        x, y, row, _ = data[f"ffi{s}_detector"]
        img = data[f"ffi{s}_field"]
        v.imshow(
            np.arcsinh(np.maximum(img, 0) / 100),
            cmap="cividis",
            origin="lower",
            vmin=0,
            vmax=np.arcsinh(200),
        )
        v.scatter(x, y, s=95, edgecolor="#ff7455", lw=1.5, facecolor="none")
        if row > 2048:
            v.axhline(y + (2048.5 - row), color="white", ls="--", lw=1)
        v.set(xticks=[], yticks=[])
        v.text(
            0.5, -0.2, f"S{s}  {tag}", ha="center", transform=v.transAxes, fontsize=9
        )
    fig.legend(
        [
            Line2D([], [], color=sea, lw=2),
            Line2D([], [], color=red, ls="--", lw=2),
            Line2D([], [], color=gold, ls=":", lw=2),
            Line2D([], [], color=muted, lw=1),
            Line2D([], [], color=ink, marker="o", mfc="white", ls=""),
        ],
        ["WD 72 min", "NS 72 min", "WD 81 min", "No pulse", "TESS 9 min"],
        loc="lower left",
        bbox_to_anchor=(0.065, 0.037),
        ncol=5,
        columnspacing=1.1,
        fontsize=9.6,
    )
    fig.text(
        0.96,
        0.051,
        "F    Red circle = target    /    dashed line = detector edge",
        ha="right",
        color=muted,
        fontsize=9,
    )
    fig.text(
        0.076,
        0.016,
        "C–D    Same filter applied to data and predictions. The dips beside the edges are a filtering effect. Bars omit one half-sector at a time.",
        fontsize=9.5,
        color=muted,
    )
    fig.savefig("lens.png", dpi=190)


if __name__ == "__main__":
    draw()
