"""One figure, regenerated from the small evidence record without archive access."""

import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

HERE = Path(__file__).parent
INK = "#152F46"
DIM = "#456074"
TEAL = "#00796E"
INDIGO = "#4E58AC"
RED = "#BC4C22"
PALE = "#DCE6E9"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": DIM,
        "xtick.color": DIM,
        "ytick.color": DIM,
        "axes.edgecolor": PALE,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "legend.frameon": False,
        "axes.axisbelow": True,
        "axes.labelpad": 7,
    }
)


def header(ax, letter, text, subtitle):
    ax.text(0, 1.17, letter + "   " + text, transform=ax.transAxes, weight="bold", size=14)
    ax.text(0, 1.075, subtitle, transform=ax.transAxes, color=DIM, size=10.1)
    ax.tick_params(length=0, pad=6)
    ax.grid(axis="y", color=PALE, lw=0.8)


def main():
    r = json.loads((HERE / "evidence.json").read_text())
    x = r["J0831"]
    data = x["nominal_data"]
    t, s, v, e = [np.array([item[k] for item in data]) for k in ["t", "s", "v", "e"]]
    apo = np.array([item["site"] == "APO" for item in data])
    best = x["fits"]["best"]
    fig = plt.figure(figsize=(14, 10.2), facecolor="white")
    fig.text(0.055, 0.951, "How long does one orbit take?", weight="bold", size=24)
    fig.text(
        0.055,
        0.911,
        "J0831+0013   /   Probable 85.68-minute orbit of a very low-mass star. The companion remains unidentified.",
        color=DIM,
        size=13,
    )
    fig.add_artist(Line2D([0.055, 0.956], [0.887, 0.887], color=PALE))
    A = fig.add_axes([0.103, 0.525, 0.37, 0.245])
    B = fig.add_axes([0.578, 0.525, 0.37, 0.245])
    header(
        A,
        "A",
        "One night at Apache Point",
        "DESI forecast with fitted offset. Green squares shifted right by 1.8 min.",
    )
    times = (t[apo] - t[apo][0]) * 1440
    m = x["DESI_to_Sloan"][0]
    A.errorbar(
        times,
        v[apo],
        e[apo],
        fmt="o",
        mfc=INDIGO,
        mec="white",
        ms=8,
        color=INDIGO,
        lw=1.6,
        capsize=3,
        zorder=4,
    )
    A.errorbar(
        times + 1.8,
        m["pred"],
        m["model_sd"],
        fmt="s",
        ms=9,
        mfc="none",
        mec=TEAL,
        mew=1.6,
        color=TEAL,
        capsize=3,
        zorder=5,
        label="DESI-only forecast (85.68 min)",
    )
    # Fit at the same six physical times. Lines just connect model evaluations.
    A.plot(times, m["pred"], color=TEAL, lw=2, zorder=2)
    A.plot(
        times,
        x["fits"]["Sloan_paper"]["model"],
        "D--",
        ms=5,
        color=RED,
        lw=1.7,
        label="62.6-min fit to Sloan",
    )
    A.set(
        xlim=(-6, 117),
        xticks=np.arange(0, 111, 20),
        xlabel="Minutes from first exposure midpoint",
        ylabel="Line-of-sight velocity (km/s)",
    )
    A.legend(
        handles=[
            Line2D([], [], color=INDIGO, marker="o", lw=0, label="Sloan"),
            Line2D(
                [], [], color=TEAL, marker="s", mfc="white", label="DESI-only forecast (85.68 min)"
            ),
            Line2D([], [], color=RED, marker="D", ls="--", label="62.6-min fit to Sloan"),
        ],
        ncol=2,
        fontsize=8.6,
        loc="upper left",
        handletextpad=0.4,
        columnspacing=0.75,
        handlelength=1.5,
        frameon=True,
        framealpha=1,
        edgecolor="none",
        facecolor="white",
    )
    header(
        B,
        "B",
        "Two telescopes, eight nights",
        "All 19 velocities folded on the joint fit. Positive means receding.",
    )
    phase = np.array(best["phase"])
    u = np.linspace(0, 1, 501)
    B.plot(u, best["K"] * np.cos(2 * np.pi * u), color=INK, lw=1.6, label="Instantaneous orbit")
    gamma = np.where(apo, *best["coef"][2:])
    for flag, marker, clr, label in [
        (~apo, "s", TEAL, "DESI (13)"),
        (apo, "o", INDIGO, "Sloan (6)"),
    ]:
        B.errorbar(
            phase[flag],
            (v - gamma)[flag],
            e[flag],
            fmt=marker,
            color=clr,
            mec="white",
            mew=1,
            ms=7,
            lw=1.6,
            capsize=3,
            label=label,
            zorder=4,
        )
    B.scatter(phase, np.array(best["model"]) - gamma, s=65, marker="_", color=INK, zorder=5, lw=1.6)
    B.set(
        xlim=(-0.025, 1.025),
        xticks=[0, 0.25, 0.50, 0.75, 1],
        xlabel="Fraction of orbit since maximum recession",
        ylabel="Velocity minus offset (km/s)",
    )
    B.legend(ncol=3, fontsize=9.4, loc="upper center", columnspacing=0.9, handlelength=1.6)
    for ax in [A, B]:
        ax.set(ylim=(-215, 270), yticks=[-200, -100, 0, 100, 200])
    fig.text(
        0.103,
        0.432,
        "Bars show 1σ errors. Lines in A connect sampled models only. Black ticks in B include the 5–26 minute exposure averages.",
        size=10.3,
        color=DIM,
    )
    C = fig.add_axes([0.103, 0.105, 0.37, 0.218])
    header(
        C,
        "C",
        "A possible pair, seen from above",
        "Illustration for a 0.30 solar-mass companion. True tilt unknown.",
    )
    C.axis("off")
    a = r["physical"]["cases"][1]["a_km"] / 1000
    left = -a * 0.3 / 0.488
    right = a * 0.188 / 0.488
    C.set(xlim=(-450, 380), ylim=(-175, 181), aspect="equal", adjustable="datalim")
    for pos in [left, right]:
        C.add_patch(
            Circle((0, 0), abs(pos), edgecolor="#D5E1E5", fill=False, lw=1.25, ls=(0, (4, 3)))
        )
    C.add_patch(
        Circle(
            (left, 0),
            r["physical"]["radius_Rsun"][1] * 695.7,
            facecolor="#BFE2EA",
            edgecolor=TEAL,
            lw=2,
        )
    )
    C.add_patch(Circle((right, 0), 28, fc="white", ec=INDIGO, ls="--", lw=1.5))
    C.text(right, 0, "?", ha="center", va="center", weight="bold", size=14, color=INDIGO)
    C.scatter([0], [0], s=34, marker="+", c=INK)
    C.text(left, 93, "Visible star", ha="center", weight="bold")
    C.text(right, 93, "Unseen companion", ha="center", weight="bold")
    C.text(left, 131, "0.188 solar masses", ha="center", size=9.8, color=DIM)
    C.text(right, 131, "Size unknown", ha="center", size=9.8, color=DIM)
    C.annotate(
        "",
        xy=(left, -96),
        xytext=(right, -96),
        arrowprops={"arrowstyle": "<->", "color": INK, "lw": 1.5},
    )
    C.text(
        0.5 * (left + right),
        -141,
        f"{a:.0f},000 km apart",
        ha="center",
        weight="bold",
        bbox=dict(facecolor="white", edgecolor="none", pad=2),
    )
    D = fig.add_axes([0.578, 0.105, 0.37, 0.218])
    header(
        D,
        "D",
        "Which periods fit all 19 spectra?",
        "Lower χ² is better. Each alternative gets its own phase and speed.",
    )
    rows = x["overview"]["joint"]["peaks"]
    group = rows["(60, 360)"][:3] + [rows["(18, 60)"][0], rows["(62.568, 62.712)"][0]]
    D.grid(False)
    D.grid(axis="x", color=PALE, lw=0.8)
    labs = ["85.68", "80.85", "91.12", "19.50", "62.6 range"]
    for i, (p, ch, k) in enumerate(group):
        color = TEAL if i == 0 else RED if i == 4 else DIM
        D.plot([0, ch], [i, i], lw=2, c=color)
        D.scatter(ch, i, s=58, c=color, zorder=3)
        D.text(ch + 7, i, f"{ch:.1f}", color=color, weight="bold", va="center", size=10.4)
    D.set(
        yticks=range(5),
        yticklabels=labs,
        ylim=(4.5, -0.5),
        xlim=(0, 270),
        xticks=[0, 50, 100, 150, 200, 250],
        xlabel="Weighted mismatch (χ²)",
        ylabel="Minutes",
    )
    D.get_yticklabels()[0].set_color(TEAL)
    D.get_yticklabels()[4].set_color(RED)
    fig.text(
        0.055,
        0.014,
        "SDSS-V DR20  ·  DESI DR1  ·  Earlier proposal from Jiang et al. (2025), Fig. 12. The 62.6-minute range spans 62.568–62.712 min.",
        color=DIM,
        size=9.6,
    )
    if "extension" in r:
        ext = r["extension"]
        fig.set_size_inches(14, 14.3)
        scale = 10.2 / 14.3

        def raise_y(z):
            return 1 - scale * (1 - z)

        for ax in fig.axes:
            xx, yy, width, height = ax.get_position().bounds
            ax.set_position([xx, raise_y(yy), width, height * scale])
        for label in fig.texts:
            xx, yy = label.get_position()
            if yy > 0.02:
                label.set_position((xx, raise_y(yy)))
        fig.artists[0].set_ydata([raise_y(0.887)] * 2)
        E = fig.add_axes([0.103, 0.078, 0.37, 0.15])
        header(
            E,
            "E",
            "Three more hydrogen lines",
            "Different wavelengths in the same 19 exposures. Lower is better.",
        )
        lines = ext["spectroscopy"]["high_lines"]["lines"]
        E.grid(False)
        E.grid(axis="x", color=PALE, lw=0.8)
        periods = list(ext["spectroscopy"]["high_lines"]["profile_cost"])
        keys = [periods[j] for j in [0, 1, 2, 4, 3]]
        left = np.zeros(5)
        for line, show, color in zip(
            ["Hepsilon", "H8", "H9"], ["Hε", "H8", "H9"], [TEAL, INDIGO, "#A7C7DC"]
        ):
            cost = np.array(
                [
                    sum(lines[site + "_" + line]["fits"][key]["cost"] for site in ["APO", "KITT"])
                    for key in keys
                ]
            )
            E.barh(range(5), cost, left=left, color=color, height=0.52, label=show)
            left += cost
        for i, c in enumerate(left):
            E.text(c + 4, i, f"{c:.1f}", va="center", weight="bold", size=10)
        E.set(
            yticks=range(5),
            yticklabels=labs,
            ylim=(4.5, -0.5),
            xlim=(0, 255),
            xlabel="Extra χ² relative to freely shifting each profile",
            ylabel="Minutes",
        )
        E.legend(loc="upper right", ncol=3, handlelength=1.1, columnspacing=1, fontsize=10)
        F = fig.add_axes([0.578, 0.078, 0.37, 0.15])
        header(
            F,
            "F",
            "Would TESS have seen an eclipse?",
            "Simulated 10-minute dips, assuming 4 electrons/s from J0831.",
        )
        for j, (k, color) in enumerate(zip(["7", "61", "88"], [TEAL, INDIGO, DIM])):
            trials = ext["occultations"][k]["offgrid"][::-1]
            values = [u["detected"] for u in trials]
            bars = F.bar(
                np.arange(3) + (j - 1) * 0.23, values, 0.21, color=color, label="Sector " + k
            )
            F.bar_label(bars, padding=2, fontsize=9)
        F.set(
            xticks=range(3),
            xticklabels=["16%", "60%", "100%"],
            ylim=(0, 343),
            yticks=[0, 64, 128, 192, 256],
            xlabel="Fraction of the primary star’s light blocked",
            ylabel="Recovered out of 256",
        )
        F.legend(ncol=3, loc="upper center", fontsize=10, handlelength=1.2, columnspacing=1.3)
    fig.savefig(HERE / "orbit.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main()
