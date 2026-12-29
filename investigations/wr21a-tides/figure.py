"""Recreate the WR 21a tests from the compact light curves and difference images."""

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

import control as c
import modes as mo
from verify import series

ink = "#192e43"
teal = "#00786e"
blue = "#2b5f92"
gold = "#b45b19"
grey = "#607384"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#b3bfca",
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "lines.linewidth": 2.1,
        "axes.axisbelow": True,
    }
)


def heading(ax, letter, label):
    ax.text(
        0,
        1.095,
        letter + "   " + label,
        transform=ax.transAxes,
        fontsize=13,
        weight="bold",
        va="bottom",
    )


def fold(ax, early, late, w):
    heading(ax, "A", "What the later TESS visits saw")
    steps = 12
    f = np.array([27 / mo.P, 0.85512])
    z = np.array([w[7], mo.train(early, f=f)[1]])
    folded = []
    for a in late:
        t = a[0] - mo.T
        t = t[abs((t / mo.P + 0.5) % 1 - 0.5) > 0.06]
        _, _, r, h = mo.one(a, f=f)
        y = np.c_[r, (h * z).sum(2)]
        pos = ((t * f[0] - mo.polar(w[7])[1] + 0.5) % 1) * steps
        folded.append([y[pos.astype(int) == j].mean(0) for j in range(steps)])
    folded = np.array(folded)
    y, model, alt = folded.mean(0).T
    x = (np.arange(steps) + 0.5) / steps - 0.5
    d = np.stack([np.delete(folded, j, 0).mean(0)[:, 0] for j in [(0, 1), (2,), (3,)]])
    err = np.maximum(
        np.std(d, 0) * np.sqrt(2), np.std(folded[:, :, 0], axis=0, ddof=1) / 2
    )
    ax.axhline(0, color="#9aaab7", lw=1)
    ax.plot(x, model, color=teal, label="27 per orbit")
    ax.plot(x, alt, "--", color=gold, label="0.85512 / day")
    ax.errorbar(
        x, y, err, fmt="o", color=ink, capsize=3, lw=1.3, ms=5.2, label="Later data"
    )
    ax.set(
        xlim=(-0.5, 0.5),
        xlabel="Cycles from predicted maximum  ·  one cycle = 28.16 hours",
        ylabel="Change in light  (parts per thousand)",
    )
    ax.set_xticks([-0.5, -0.25, 0, 0.25, 0.5])
    ax.grid(axis="y", color="#e8edf0")
    lim = max(2.5, np.max(abs(y) + err))
    ax.set_ylim(-lim * 1.1, lim * 1.45)
    ax.legend(
        frameon=False,
        ncol=3,
        loc="upper center",
        handlelength=2,
        columnspacing=1,
        fontsize=9.4,
    )
    ax.text(
        0,
        1.018,
        "Both forecasts from 2019–21 data  ·  errors across visits",
        color=grey,
        transform=ax.transAxes,
    )


def family(ax, early, late):
    heading(ax, "B", "Which predictions repeated?")
    a = mo.forecasts(early, late)
    x = np.arange(len(a))
    ax.set_yscale("log")
    ax.axhspan(0.2, 5, color="#e5f3ef")
    for t, u, v in zip(x, a[:, 10], a[:, 11], strict=True):
        ax.plot([t, t], np.array([u, v]) / 327.68, lw=1.25, color="#96a7b6")
    ax.scatter(
        x,
        a[:, 10] / 327.68,
        facecolor="white",
        edgecolor=grey,
        s=32,
        zorder=3,
        label="One wave",
    )
    ax.scatter(
        x,
        a[:, 11] / 327.68,
        c=[teal if n == 27 else ink for n in mo.N],
        s=46,
        zorder=4,
        label="All ten tried",
    )
    ax.set(
        xticks=x,
        xticklabels=mo.N,
        ylim=(0.25, 160),
        xlim=(-0.6, 9.6),
        xlabel="Waves per orbit",
        ylabel="Scrambles matching or beating data  (%)",
    )
    ax.set_yticks(
        [0.5, 1, 2, 5, 10, 25, 50, 100],
        labels=["0.5", "1", "2", "5", "10", "25", "50", "100"],
    )
    ax.text(7.3, 1.55, "1.7%", weight="bold", color=teal, fontsize=10)
    ax.text(-0.35, 3.0, "5% family screen", color=teal, fontsize=9)
    ax.legend(
        frameon=False,
        ncol=2,
        loc="lower left",
        handletextpad=0.15,
        columnspacing=1,
        fontsize=9.2,
    )
    ax.text(
        0,
        1.018,
        "The primary test at seven waves failed  ·  14.8% on its own",
        color=grey,
        transform=ax.transAxes,
    )


def confirm(ax, m, w):
    heading(ax, "C", "Did other telescopes agree?")
    _, _, trim = c.neighbors(m, w)
    ax.axvline(0, color="#9aaab7", lw=1.2)
    for j, k in enumerate(["G", "clean", "g", "V"]):
        data = m[k] if k != "clean" else trim["G"]
        row = c.independent(data, w)[0][7]
        color = teal if k in ["g", "clean"] else ink
        ax.errorbar(
            row[2],
            3 - j,
            xerr=max(row[3:5]),
            fmt="o",
            ms=7,
            color=color,
            capsize=4,
            lw=1.8,
        )
        ax.text(5.1, 3 - j, f"{row[2]:+.2f}", ha="right", va="center", color=color)
    ax.set(
        yticks=range(4),
        yticklabels=["ASAS-SN  V", "ASAS-SN  g", "Gaia  G*", "Gaia  G"],
        xlim=(-1.55, 5.35),
        ylim=(-0.7, 3.7),
        xlabel="Signal at the predicted phase  (parts per thousand)",
    )
    ax.grid(axis="y", color="#e8edf0")
    ax.text(
        0,
        1.018,
        "Positive supports the prediction  ·  errors by year or week",
        color=grey,
        transform=ax.transAxes,
    )
    ax.text(
        0,
        -0.29,
        "* Excludes three scans flagged by neighboring stars alone.",
        transform=ax.transAxes,
        fontsize=9.4,
        color=grey,
    )


def images(ax, m):
    heading(ax, "D", "Where does the wave come from?")
    ax.text(
        0,
        1.018,
        "Circle = eclipse peak   ·   × = bright neighbor 61″ away",
        color=grey,
        transform=ax.transAxes,
    )
    ax.set_axis_off()
    for i, s in enumerate([90, 99]):
        d = m[f"D{s}"]
        r, j = np.unravel_index(d[0].argmax(), d[0].shape)
        ax.text(
            0.04,
            0.708 - i * 0.505,
            f"S{s}",
            transform=ax.transAxes,
            va="center",
            weight="bold",
        )
        for k, v in enumerate(d):
            x = 0.10 + k * 0.43
            sub = ax.inset_axes([x, 0.48 - i * 0.505, 0.36, 0.435])
            limit = [110, 11][k]
            norm = mpl.colors.Normalize(-limit, limit)
            pic = sub.imshow(
                v, cmap="RdBu_r", origin="lower", norm=norm, interpolation="nearest"
            )
            sub.add_patch(
                Circle((j, r), 1.03, edgecolor="#192e43", facecolor="none", lw=1.3)
            )
            nx, ny = c.centers()[f"S{s}"][1]
            sub.plot(nx, ny, "x", color="#15141a", ms=8, mew=2)
            sub.set_axis_off()
            if i == 0:
                sub.set_title(
                    ["Eclipse loss", "In-phase light"][k],
                    fontsize=10,
                    weight="bold",
                    pad=2.5,
                )
            else:
                cb = ax.inset_axes([x + 0.03, -0.113, 0.30, 0.04])
                ax.figure.colorbar(
                    pic, cax=cb, orientation="horizontal", ticks=[-limit, 0, limit]
                )
                cb.tick_params(axis="x", labelsize=8, pad=1)
    ax.text(
        0.50,
        -0.29,
        "Electrons / second per pixel  ·  S99 is the least localized",
        transform=ax.transAxes,
        color=grey,
        ha="center",
        fontsize=9.4,
    )


def main():
    with np.load("light.npz") as m:
        early, late = series(m)
        w = mo.train(early)
        fig, ax = plt.subplots(2, 2, figsize=(12.7, 9.25))
        fig.subplots_adjust(
            left=0.111, bottom=0.122, top=0.802, right=0.96, hspace=0.61, wspace=0.29
        )
        fig.text(
            0.055,
            0.94,
            "WR 21a   /   One brightness wave kept time",
            size=22,
            weight="bold",
        )
        fig.text(
            0.055,
            0.895,
            "Only the wave repeating 27 times per orbit passed the four-visit test. Its physical origin remains open.",
            size=12,
            color=grey,
        )
        fold(ax[0, 0], early, late, w)
        family(ax[0, 1], early, late)
        confirm(ax[1, 0], m, w)
        images(ax[1, 1], m)
        fig.savefig("tides.png", dpi=190, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    main()
