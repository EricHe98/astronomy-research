"""Publication figure from the same strips and selectors used in verify.py."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from reduce import KS
from ridge import bend, peaks, spine
from stis import r
from verify import BT, FLOOR, GROUND, GTEST, WT, old, tracks
from verify import years as early

ink = "#162b41"
teal = "#006c70"
gold = "#b54412"
slate = "#69798d"
blue = "#4660a0"
mpl.rcParams.update(
    {
        "font.size": 10.5,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#acb6bd",
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.titlecolor": ink,
        "axes.titleweight": "bold",
    }
)


def header(x, y, s, sub):
    fig.text(x, y, s, fontsize=14, weight="bold")
    fig.text(x, y - 0.023, sub, color=slate, fontsize=10.6)


def main():
    global fig
    a = np.load("strips.npz")
    deep = np.load("late.npz")
    w, b = tracks(a)
    fig = plt.figure(figsize=(14.3, 11.3), facecolor="white")
    fig.text(
        0.055,
        0.958,
        "AU Mic   /   Probable outward shift of a dust arch by about 5 au",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.055,
        0.926,
        "The measured 2017–22 shift ranges from 4.75 to 5.41 au as the pixel mask changes. The 2023 and 2024 infrared forecasts failed.",
        fontsize=12,
    )
    header(
        0.055,
        0.873,
        "A    Hubble traces the inner arch",
        "Southeast. Triangles mark peaks. Last row uses the BAR5 mask.",
    )
    header(
        0.545,
        0.873,
        "B    Only the inner track follows the forecast",
        "Bars show a 0.07″ floor. The second optical peak has an uncertain identity.",
    )
    left = 0.084
    for j, (year, img, positions) in enumerate(
        zip(
            [2017, 2019, 2020, 2021, 2022], [*a["wedge"][2:], a["bar2022"]], [*w, b[-1]]
        )
    ):
        ax = fig.add_axes([left, 0.766 - j * 0.0625, 0.396, 0.060])
        ax.set_facecolor("#101126")
        ax.imshow(
            img * r**2,
            origin="lower",
            cmap="magma",
            extent=[-4.0125, 4.0125, -0.6125, 0.6125],
            aspect="auto",
            vmin=-0.45,
            vmax=5.8,
        )
        hh = spine(img)
        keep = (r > 0.95) & (r < 3.55)
        ax.plot(r[keep], hh[keep], color="white", lw=0.8, alpha=0.7)
        ax.axvline(1.36, color="white", lw=1, dashes=[2, 3], alpha=0.64)
        for p, c in zip(positions, ["#67f8f4", "#ffc092"]):
            ax.plot(p, 0.29, "v", ms=7, color=c, mec="#212642", mew=0.5)
        ax.set(
            xlim=(0.85, 3.56),
            ylim=(-0.29, 0.4),
            yticks=[],
            xticks=[1, 1.5, 2, 2.5, 3, 3.5],
        )
        ax.text(
            -0.025,
            0.49,
            str(year),
            transform=ax.transAxes,
            ha="right",
            va="center",
            weight="bold",
        )
        ax.tick_params(axis="x", length=0, labelbottom=j == 4)
        if j == 4:
            ax.set_xlabel("Projected separation (arcsec)   •   star to the left")
        for edge in ax.spines.values():
            edge.set_visible(False)
    fig.text(
        left,
        0.458,
        "Common stretch × separation². White dashes mark the 2017 position.",
        fontsize=9.7,
        color=slate,
    )
    ax = fig.add_axes([0.594, 0.513, 0.363, 0.312])
    ax.set(
        xlim=(2017.4, 2022.92),
        ylim=(1.11, 3.4),
        xticks=np.arange(2018, 2023),
        ylabel="Projected separation (arcsec)",
    )
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.grid(axis="y", color="#e1e6e8")
    ax.axhline(1.36, color=slate, lw=1.3, ls=":")
    tt = np.linspace(2017.77, 2022.55)
    # Unweighted fits to the historical table, allowing 0.07 arcsec per date.
    t = early[1:]
    sig = FLOOR * np.sqrt(
        1 / len(t) + (tt - t.mean()) ** 2 / np.sum((t - t.mean()) ** 2)
    )
    for j, col in enumerate([teal, gold]):
        q = old(tt)[:, j]
        ax.fill_between(tt, q - sig, q + sig, color=col, alpha=0.105, lw=0)
        ax.plot(tt, q, color=col, ls="--", lw=1.6)
        for dates, d, marker in [(WT[2:], w, "o"), (BT, b, "s")]:
            ax.errorbar(
                dates,
                d[:, j],
                FLOOR,
                fmt=marker,
                mfc=col if marker == "o" else "white",
                ms=6.6,
                mew=1.5,
                capsize=2.5,
                color=col,
                lw=1.3,
            )
    ax.annotate(
        "Second crest", xy=(2019.42, 2.91), color=gold, weight="bold", ha="center"
    )
    ax.annotate(
        "Inner crest", xy=(2020.7, 1.84), color=teal, weight="bold", ha="center"
    )
    clean = peaks(a["clean"][-1])[0, 0]
    ax.scatter([BT[-1]], [clean], marker="x", s=46, color=ink, zorder=6)
    ax.annotate(
        "Strict mask",
        xy=(BT[-1], clean),
        xytext=(2022.76, 2.12),
        ha="right",
        color=ink,
        fontsize=9.2,
        arrowprops={"arrowstyle": "-", "color": ink, "lw": 0.9},
    )
    ax.annotate("Stall", xy=(2022.75, 1.22), color=slate, ha="right")
    ax.legend(
        handles=[
            Line2D([], [], ls="none", marker=m, color=ink, mfc=f, label=l)
            for m, f, l in [("o", ink, "WEDGE"), ("s", "white", "BAR5")]
        ]
        + [Line2D([], [], ls="--", color=slate, label="Early trend ±1σ")],
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.10),
        frameon=False,
        fontsize=9.8,
        handlelength=1.5,
        columnspacing=1.2,
    )
    header(
        0.055,
        0.402,
        "C    A separate check from Chile",
        "VLT H band. Local bend above a chord, with the opposite side in grey.",
    )
    header(
        0.545,
        0.402,
        "D    The 2023–24 infrared test failed",
        "352 integrations per late night. Weak bends do not prove dispersal.",
    )
    for panel, ys in enumerate([[2018, 2019, 20210903], [2021, 2023, 2024]]):
        for j, y in enumerate(ys):
            ax = fig.add_axes(
                [[left, 0.594][panel], 0.276 - j * 0.092, [0.396, 0.363][panel], 0.082]
            )
            f = GTEST[GROUND.index(y)]
            h = spine(deep[f"deep{y}"][0] if y in (2023, 2024) else a[f"vlt{y}"])
            v = bend(h) * 1000
            ax.axhline(0, color="#bec8ce", lw=0.8)
            ax.axvline(1.36, ls=":", color=slate, lw=1.5)
            ax.axvline(f, ls="--", color=teal, lw=1.4)
            ax.plot(r, v[::-1], color="#96a1b1", lw=1.3)
            if panel and j:
                for case, c in [(1, blue), (2, gold)]:
                    ax.plot(
                        r,
                        bend(spine(deep[f"deep{y}"][case])) * 1000,
                        color=c,
                        lw=1.1,
                        alpha=0.87,
                    )
            ax.plot(r, v, color=ink, lw=2.15)
            title = {20210903: "3 Sep 2021", 2021: "11 Sep 2021"}.get(y, str(y))
            ax.text(
                0.97,
                0.77,
                title,
                ha="right",
                transform=ax.transAxes,
                weight="bold",
                fontsize=10.5,
                bbox={
                    "facecolor": "white",
                    "alpha": 0.8,
                    "edgecolor": "none",
                    "pad": 1,
                },
            )
            ax.set(xlim=(1.2, 2.62), ylim=(-52, 105), yticks=[0, 50, 100])
            ax.tick_params(labelbottom=j == 2)
            if j == 2:
                ax.set_xlabel("Projected separation (arcsec)")
            if j == 1:
                ax.set_ylabel("Local bend (milliarcsec)")
    fig.text(
        0.056,
        0.022,
        "Dotted line = stall     •     Teal dashes = Hubble prediction     •     Dark = measured southeast     •     Blue / rust = added compact / broad bend",
        fontsize=10.4,
        color=ink,
    )
    # Preserve the physical size of the four original panels and give the independent
    # 2022 test its own row, including the two failed nights.
    scale = 11.3 / 14.25
    fig.set_size_inches(14.3, 14.25)
    for ax in fig.axes:
        x, y, w, height = ax.get_position().bounds
        ax.set_position([x, 1 - (1 - y) * scale, w, height * scale])
    for lab in fig.texts:
        x, y = lab.get_position()
        lab.set_position((x, 1 - (1 - y) * scale))
    header(
        0.055,
        0.176,
        "E    A second infrared band at the 2022 Hubble position",
        "VLT Kₛ. Only 3 July passes both tests. We required two nights with a crest and a bend above 20 mas near 1.84″.",
    )
    for j, (key, label) in enumerate(zip(KS, ["10 June", "3 July", "31 July"])):
        ax = fig.add_axes([left + 0.303 * j, 0.051, 0.267, 0.081])
        h = spine(a[key])
        v = bend(h) * 1000
        ax.axhline(0, color="#bec8ce", lw=0.8)
        ax.axhline(20, color=gold, lw=1, ls=":")
        ax.axvline(1.84, color=teal, lw=1.4, ls="--")
        ax.plot(r, v[::-1], color="#96a1b1", lw=1.3)
        ax.plot(r, v, color=ink, lw=2.15)
        ax.set(
            xlim=(1.2, 2.62),
            ylim=(-52, 105),
            yticks=[0, 50, 100],
            xlabel="Projected separation (arcsec)",
        )
        ax.text(0.96, 0.76, label, ha="right", transform=ax.transAxes, weight="bold")
        if j == 0:
            ax.set_ylabel("Local bend (mas)")
    fig.savefig("arches.png", dpi=170)


if __name__ == "__main__":
    main()
