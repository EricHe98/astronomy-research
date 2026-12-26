"""Render the one evidence plate entirely from the published numerical record."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

HERE = Path(__file__).parent
INK = "#142d42"
BLUE = "#1962ac"
RED = "#b84428"
GREEN = "#007c72"
OCHRE = "#b8640a"
VIOLET = "#785394"
MUTE = "#536978"
PAPER = "#f2f6f7"


def draw():
    d = json.loads((HERE / "evidence.json").read_text(encoding="utf-8"))
    obs = d["epochs"]
    main = ["BOSS 2010", "DESI 2021", "SDSS-V 2022"]
    assert len(obs) == 6 and all(abs(r["ca_k_absorption"]["ew_A"]) < 2*r["ca_k_absorption"]["sigma_A"] for r in obs.values())
    for case in d["profiles"].values():
        for tag, names in [("strong", main), ("strong_unselected", main[:2]),
                           ("weak", [k for k in obs if k not in main])]:
            gain = np.array([[case["epochs"][n][k]["gain_chi2"]
                              for k in d["conditional_models"]] for n in names]).sum(axis=0)
            np.testing.assert_allclose(gain[0]-gain, case[tag]["delta_chi2"], atol=2e-5)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": MUTE,
            "ytick.color": MUTE,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#adc1ca",
        }
    )
    fig = plt.figure(figsize=(14, 13.6), facecolor="white")

    def text(x, y, s, sz=11, col=INK, weight="normal", **kw):
        fig.text(x, y, s, fontsize=sz, color=col, weight=weight, **kw)

    text(0.045, 0.96, "J2307−0002    /    A calcium signal across twelve years", 23, weight="bold")
    text(
        0.045,
        0.932,
        "Broad emission repeats. A rotating ring and a three-component profile fit almost equally well.",
        13,
        MUTE,
    )
    text(0.045, 0.888, "A    How a ring can split one line", 14, weight="bold")
    ring = fig.add_axes([0.046, 0.727, 0.37, 0.143])
    ring.axis("off")
    ring.set_xlim(-2.05, 2.05)
    ring.set_ylim(-1.03, 1.03)
    ring.set_aspect("equal")
    for x0, x1, col in [(np.pi / 2, 1.5 * np.pi, BLUE), (-np.pi / 2, np.pi / 2, RED)]:
        theta = np.linspace(x0, x1, 256)
        for a, opacity, width in [(1.24, 0.14, 22), (1.05, 0.35, 5), (1.43, 0.7, 1.5)]:
            ring.plot(
                a * np.cos(theta),
                0.315 * a * np.sin(theta),
                c=col,
                alpha=opacity,
                lw=width,
                solid_capstyle="butt",
            )
    for x, col, sgn, s in [(-1.24, BLUE, -1, "Toward us"), (1.24, RED, 1, "Away from us")]:
        ring.annotate(
            "",
            (x, 0.6 * sgn),
            (x, -0.21 * sgn),
            arrowprops=dict(arrowstyle="-|>", color=col, lw=2, mutation_scale=16),
        )
        ring.text(x, 0.75 * sgn, s, color=col, weight="bold", ha="center", va="center", fontsize=11)
    ring.add_patch(Circle((0, 0), 0.14, fc="#ffe4a5", ec=INK, lw=1.3))
    ring.annotate(
        "White dwarf",
        xy=(0, 0.14),
        xytext=(-0.28, 0.66),
        ha="center",
        arrowprops=dict(arrowstyle="-", color=MUTE),
    )
    ring.text(0.1, -0.81, "Observer below", ha="center", color=MUTE, fontsize=10)
    text(0.045, 0.715, "Illustration only. The tilt and size are uncertain.", 10, MUTE)
    text(0.46, 0.888, "B    Six observations, three clear detections", 14, weight="bold")
    ax = fig.add_axes([0.518, 0.751, 0.43, 0.112])
    ax.axhline(0, c=MUTE, lw=0.9)
    ax.set_xlim(1998, 2026)
    ax.set_ylim(-4, 53)
    ax.set_xticks([2000, 2005, 2010, 2015, 2020, 2025])
    ax.set_yticks([0, 15, 30, 45])
    ax.set_ylabel("Total emission (Å)", labelpad=7)
    for key, q in obs.items():
        year = 2000 + (q["MJD"] - 51544.5) / 365.25
        good = key in main
        ax.errorbar(
            year,
            q["total"],
            yerr=q["full_error"],
            fmt="o",
            mfc=GREEN if good else "white",
            mec=GREEN if good else MUTE,
            ecolor=GREEN if good else MUTE,
            capsize=3,
            lw=1.5,
            ms=7,
            mew=1.4,
        )
    text(
        0.46,
        0.715,
        "Open circles mark weaker evidence. No significant fading is seen in 2024.",
        10,
        MUTE,
    )
    text(0.045, 0.661, "C    The same three lines at two telescopes", 15, weight="bold")
    handles = [
        Line2D([], [], color=INK, marker="o", lw=0, label="Data ± 1σ", ms=5),
        Line2D([], [], color=GREEN, lw=2.4, label="Gas ring"),
        Line2D([], [], color=OCHRE, ls="--", lw=1.8, label="One broad peak"),
        Line2D([], [], color=VIOLET, ls=":", lw=2, label="Three components"),
    ]
    fig.legend(
        handles=handles,
        loc="center right",
        bbox_to_anchor=(0.963, 0.666),
        ncol=4,
        frameon=False,
        handlelength=2,
        columnspacing=1.25,
        fontsize=10,
    )
    gs = fig.add_gridspec(
        4, 3, left=0.146, right=0.95, bottom=0.115, top=0.605, hspace=0.13, wspace=0.085
    )
    for j, name in enumerate(main):
        for i, line in enumerate(
            ["Ca II\n8500 Å", "Ca II\n8544 Å", "Ca II\n8665 Å", "Hydrogen\n8601 Å"]
        ):
            ax = fig.add_subplot(gs[i, j])
            ax.set_facecolor(PAPER if i == 3 else "white")
            ax.axhline(1, color="#93aab5", lw=1.0)
            ax.axvline(0, color="#c7d4d8", lw=0.8)
            arr = np.array(obs[name]["bins"][i])
            x, n, y, err, disk, one, three, h = arr.T
            ax.errorbar(x, 1 + y, yerr=err, color=INK, fmt="o", markersize=3.4, lw=1.0, zorder=4)

            def model(f, col, ls, lw):
                # Do not bridge a missing velocity bin.
                groups = np.split(np.arange(len(x)), np.flatnonzero(np.diff(x) > 125) + 1)
                for g in groups:
                    ax.plot(x[g], 1 + f[g], lw=lw, c=col, ls=ls)

            model(disk, GREEN, "-", 2.3)
            if i < 3:
                model(one, OCHRE, "--", 1.6)
                model(three, VIOLET, ":", 1.9)
            else:
                model(h, RED, "--", 2.0)
            ax.set(
                xlim=(-735, 735),
                ylim=(0.38, 2.24),
                xticks=[-600, -300, 0, 300, 600],
                yticks=[0.5, 1, 1.5, 2],
            )
            ax.tick_params(length=2.8, labelsize=9, labelleft=(j == 0), labelbottom=(i == 3))
            if not j:
                ax.text(
                    -0.24,
                    0.52,
                    line,
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                    fontsize=11,
                    weight="bold",
                )
            if i == 0:
                ax.set_title(
                    ["2010   ·   Sloan / BOSS", "2021   ·   DESI", "2022   ·   Sloan / SDSS-V"][j],
                    fontsize=12.5,
                    color=INK,
                    weight="bold",
                    pad=9,
                )
    text(
        0.55,
        0.074,
        "Speed along the line of sight (km/s)     ·     negative approaches us, positive recedes",
        11,
        ha="center",
    )
    text(
        0.045,
        0.042,
        "Each panel shows light relative to its local baseline of 1. The bottom row tests a separate hydrogen line.",
        10.5,
        MUTE,
    )
    text(
        0.045,
        0.021,
        "Red dashes show what the hydrogen model predicts there. No comparable peak repeats. The plotted curves are fitted means.",
        10.5,
        MUTE,
    )
    fig.savefig(HERE / "calcium.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw()
