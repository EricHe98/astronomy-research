"""Rebuild the phase measurements and the deciding observation."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse

from aliases import KEYS, RIVALS, beating, campaigns, refined
from clock import TAU, F, block, clean, unit, wrap
from ground import fit, reduce
from predict import data, sector

INK = "#152e43"
TEAL = "#007365"
ORANGE = "#bd5023"
BLUE = "#3c61ae"
LIGHT = "#dde5eb"
FADE = "#526474"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": FADE,
        "ytick.color": FADE,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": LIGHT,
        "axes.titleweight": "bold",
        "axes.titlepad": 13,
        "legend.frameon": False,
        "legend.fontsize": 9.8,
    }
)


def title(ax, txt):
    ax.set_title(txt, loc="left", fontsize=13)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=LIGHT, lw=0.8)


def fold(ax, t, y, s, group, nuis, order, z, color, marker, label):
    # Remove nuisance terms conditional on the measured sinusoid, keeping
    # all residual structure in each folded bin. Cluster at physical repeats.
    r = y - unit(t * F) @ z
    loss = y.copy()
    for k in np.unique(nuis):
        take = nuis == k
        x = t[take] - t[take].mean()
        X = np.vander(x, order + 1)
        loss[take] -= (
            X @ np.linalg.lstsq(X / s[take, None], r[take] / s[take], rcond=None)[0]
        )
    x = wrap(t * F)
    cells = np.floor((x + 0.5) * 12)
    for b in range(12):
        sel = cells == b
        w = 1 / s[sel] ** 2
        w /= w.sum()
        a = w @ loss[sel]
        k, g = np.unique(group[sel], return_inverse=True)
        assert len(k) >= 2
        grouped = np.bincount(g, weights=w * (loss[sel] - a))
        err = max(
            np.linalg.norm(grouped) * np.sqrt(len(k) / (len(k) - 1)),
            np.linalg.norm(w * s[sel]),
        )
        ax.errorbar(
            w @ x[sel] * 1440 / F,
            -1000 * a,
            yerr=1000 * err,
            color=color,
            marker=marker,
            ms=5,
            capsize=2,
            lw=1.1,
        )
    xx = np.linspace(-0.5, 0.5, 300)
    ax.plot(xx * 1440 / F, -1000 * unit(xx) @ z, color=color, label=label, lw=2)
    ax.set(
        xlim=(-11.6, 11.6),
        xticks=[-10, -5, 0, 5, 10],
        ylim=(-15.5, 15.5),
        ylabel="Relative light  (parts per thousand)",
        xlabel="Minutes from phase zero on the published period",
    )
    ax.axhline(0, color=FADE, alpha=0.35, lw=0.8)


def draw():
    fig = plt.figure(figsize=(14.8, 10.5), facecolor="#fcfcfa")
    gs = fig.add_gridspec(
        2, 2, left=0.075, right=0.965, top=0.804, bottom=0.108, hspace=0.49, wspace=0.21
    )
    a, b, c, d = [fig.add_subplot(x) for x in gs]
    for ax in (a, b, c, d):
        ax.set_facecolor("#fcfcfa")
    fig.text(
        0.061,
        0.949,
        "WD 1054−226    /    WHITE DWARF DEBRIS                                         2019 – 2026",
        size=11,
        weight="bold",
        color=TEAL,
    )
    fig.text(
        0.06,
        0.899,
        "The 23-minute signal persists, but its dips move",
        size=23,
        weight="bold",
    )
    fig.text(
        0.062,
        0.861,
        "Five TESS sectors and four ground campaigns test whether the same dust pattern returns on time.",
        size=12,
        color=FADE,
    )
    icon = fig.add_axes([0.802, 0.854, 0.162, 0.113])
    icon.set(xlim=(-3, 3), ylim=(-1.25, 1.25), aspect="equal")
    icon.axis("off")
    icon.add_patch(Ellipse((0, 0.21), 5.4, 1.0, fill=False, lw=2, color="#adbfc2"))
    icon.add_patch(Circle((0, 0.21), 0.49, fc="#fdedb7", ec="#bb883a"))
    for x in np.linspace(-2.42, 2.42, 9):
        icon.add_patch(
            Ellipse(
                (x, 0.21 - 0.5 * np.sqrt(1 - (x / 2.7) ** 2)),
                0.44,
                0.19,
                angle=5 * x,
                fc=TEAL,
                alpha=0.85,
            )
        )
    icon.text(
        0,
        -1.03,
        "Dust crossing the star  ·  schematic",
        size=8.4,
        ha="center",
        color=FADE,
    )
    rows = list(map(sector, KEYS))
    curve = reduce(np.load("sinistro.npz"))
    extra = [fit(curve[curve[:, 5] == k]) for k in range(4)]
    title(a, "A    February 2026  ·  the early forecast misses")
    t, y, s = clean(data(100))
    use = np.isin(block(t), block(rows[-1]["t"]))
    t, y, s = t[use], y[use], s[use]
    fold(
        a,
        t,
        y,
        s,
        block(t) // 2,
        np.floor(4 * t / (65 / F)),
        1,
        rows[-1]["z"],
        TEAL,
        "o",
        "TESS 100",
    )
    xx = np.linspace(-0.5, 0.5, 300)
    wt = np.array([1 / r["err"] ** 2 for r in rows[:2]])
    amplitude = np.linalg.norm((wt / wt.sum()) @ np.array([r["z"] for r in rows[:2]]))
    a.plot(
        xx * 1440 / F,
        -1000 * amplitude * np.cos(TAU * (xx - RIVALS[0][1])),
        ls="--",
        color=ORANGE,
        lw=2,
        label="2019 + 2021 forecast",
    )
    a.legend(loc="upper left", ncol=2)
    a.annotate(
        "",
        xy=(RIVALS[0][1] * 1440 / F, -10.7),
        xytext=(rows[-1]["ph"] * 1440 / F, -10.7),
        arrowprops={"arrowstyle": "<->", "color": INK},
    )
    a.text(3.85, -13.6, "7.8 min early", ha="center", size=10, weight="bold")
    title(b, "B    Las Cumbres  ·  the ground signal shifts too")
    for j, color, marker in [(1, BLUE, "s"), (2, ORANGE, "D")]:
        v = curve[curve[:, 5] == j]
        fold(
            b,
            *v[:, :3].T,
            np.floor(v[:, 0]),
            v[:, 4],
            2,
            extra[j]["z"],
            color,
            marker,
            ["", "January 2024", "March 2024"][j],
        )
    b.legend(loc="upper left", ncol=2)
    b.text(
        0.5,
        0.045,
        "6.6 ± 0.9 min earlier in March, modulo one cycle",
        ha="center",
        transform=b.transAxes,
        size=10,
        weight="bold",
    )
    title(c, "C    Timing residuals  ·  nearest predicted dip")
    center = RIVALS[0][1]
    pos = [0, 1, 2, 3, 4, 5, 6, 7, 8]
    obs = [
        rows[0],
        rows[1],
        extra[0],
        rows[2],
        extra[1],
        extra[2],
        rows[3],
        extra[3],
        rows[4],
    ]
    for ground, marker, color, label in [
        (False, "o", TEAL, "TESS"),
        (True, "s", BLUE, "LCO"),
    ]:
        ids = [i for i, r in enumerate(obs) if ("epoch" not in r) == ground]
        ys = np.array([wrap(obs[i]["ph"] - center) * 1440 / F for i in ids])
        err = [obs[i]["err"] / obs[i]["amp"] / TAU * 1440 / F for i in ids]
        c.errorbar(
            ids, ys, yerr=err, color=color, fmt=marker, ms=7, capsize=3, label=label
        )
    c.axhline(0, lw=1.4, ls="--", color=ORANGE, label="Early forecast")
    f, ph = RIVALS[2]
    tc = np.array([r.get("epoch", r["t"]) for r in obs])
    c.scatter(
        np.array(pos) + 0.15,
        wrap(ph - (f - F) * tc - center) * 1440 / F,
        s=55,
        lw=1.6,
        marker="x",
        color=INK,
        label="TESS runner-up",
    )
    c.set_xticks(
        pos,
        ["S9", "S36", "22–23", "S63", "Jan 24", "Mar 24", "S90", "Jun 25", "S100"],
        rotation=35,
        ha="right",
        fontsize=9.5,
    )
    c.set(
        ylim=(-11.55, 11.55),
        ylabel="Minutes late (+) or early (−)",
        xlabel="Campaign in date order  ·  gaps compressed",
    )
    c.legend(
        loc="upper left",
        ncol=2,
        bbox_to_anchor=(0, 1.01),
        fontsize=8.7,
        columnspacing=1,
    )
    title(d, "D    Can one clock fit all nine campaigns?")
    g = campaigns(curve)
    allrows = rows + g
    modes, (_, free, _) = refined(allrows)
    split = refined(rows)[1][2] + refined(g)[1][2]
    pair = beating(allrows)[1]
    val = np.array([modes[0, 3], max(free) - max(split), max(free) - pair, 0.0])
    names = [
        "One clock, changing amplitude",
        "One clock + constant colour lag",
        "Two steady waves",
        "Separate phases, shared frequency",
    ]
    d.set(
        xlim=(0, 108),
        ylim=(-0.6, 3.95),
        yticks=[],
        xlabel="Loss of fit relative to separate phases   ·   smaller is better",
    )
    for i, x in enumerate(val):
        at = 3 - i
        d.barh(at, x, height=0.28, color=[ORANGE, "#af694c", FADE, TEAL][i])
        d.text(0.1, at + 0.23, names[i], size=10.5)
        d.text(x + 1.2, at, f"{x:.1f}", va="center", weight="bold")
    d.text(
        0,
        -0.48,
        "Retrospective scores, without a parameter penalty",
        size=9.4,
        color=FADE,
    )
    fig.text(
        0.06,
        0.022,
        "A–B   Folds at 1,385.7959 s. Error bars group TESS cycles or ground nights.     C   Measurement errors only.     D   Weighted squared amplitude scores, not odds.",
        size=10,
        color=FADE,
    )
    fig.savefig("shadows.png", dpi=175)


if __name__ == "__main__":
    draw()
