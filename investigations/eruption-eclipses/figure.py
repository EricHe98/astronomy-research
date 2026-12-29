"""One event in context, the forward comparison and both samples."""

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
from archive import ROOT, unpack
from verify import census, SHORT
from measure import period, zero, reduce, locate
from profile_check import aligned, branch_profiles, inspect, stress, PH

INK = "#162D41"
MUTED = "#456078"
TEAL = "#007B77"
ORANGE = "#BE501C"
BLUE = "#2159A4"
LIGHT = "#E1E9EF"
mpl.rcParams.update(
    {
        "font.size": 10.5,
        "font.family": "DejaVu Sans",
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "legend.frameon": False,
        "axes.labelpad": 6,
    }
)


def title(ax, s, note):
    ax.text(0, 1.135, s, transform=ax.transAxes, fontsize=13, fontweight="bold")
    ax.text(0, 1.048, note, transform=ax.transAxes, fontsize=9.8, color=MUTED)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=LIGHT, lw=0.7)


def show():
    fig, ((a, b), (c, e)) = plt.subplots(2, 2, figsize=(13, 9.6))
    fig.subplots_adjust(
        left=0.078, right=0.977, bottom=0.114, top=0.81, wspace=0.22, hspace=0.57
    )
    fig.text(
        0.036,
        0.946,
        "Z Chamaeleontis  /  A shallower, wider eclipse on the way up",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.037,
        0.908,
        "Five well-covered short eruptions from TESS, including one outside the two-minute target series. One star passes in front of a luminous disk.",
        fontsize=11.2,
        color=MUTED,
    )
    with np.load(ROOT / "cadences.npz") as d:
        df = census(d)
        t, y = unpack(d, 63)
        p = period(63)
        x = reduce(t, y, p, zero(t, y, p))
        (ev,) = locate(x)
        up, down = branch_profiles(x, ev, aligned(t, y, p, x)[0])
        m, fixed, stats, v = inspect(t, y, 63)
        dt = x[:, 0] - ev[1]
        f = (x[:, 1] - ev[3]) / ev[4]
        title(
            a,
            "A    Match the same brightness twice",
            "March 2023  ·  Sector 63  ·  one point per orbit outside eclipse",
        )
        a.axhspan(0.35, 0.75, color=LIGHT, zorder=-2)
        for level in np.arange(35, 76, 10):
            a.axhline(level / 100, c="#adbcca", lw=0.7, ls=":")
        for sel, col in [(dt <= 0, ORANGE), (dt > 0, TEAL)]:
            a.scatter(dt[sel], f[sel], s=17, c=col, edgecolors="white", lw=0.4)
        a.set(
            xlim=(-1.57, 3.5),
            ylim=(-0.07, 1.24),
            xlabel="Days from the sampled peak",
            ylabel="Brightness above baseline  /  peak rise",
        )
        a.text(-1.41, 0.87, "Rising", color=ORANGE, weight="bold")
        a.text(1.1, 0.83, "Fading", color=TEAL, weight="bold")
        a.text(2.1, 0.55, "5 matched\nlevels", va="center", color=MUTED, fontsize=10)
        # Schematic on the sky, unrelated to the data coordinates.
        inset = a.inset_axes([0.68, 0.735, 0.31, 0.255])
        inset.set(xlim=(-1, 1), ylim=(-0.5, 0.5))
        inset.axis("off")
        for w, col in [(1.65, "#f7cc92"), (1.21, "#f2a254"), (0.59, ORANGE)]:
            inset.add_patch(Ellipse((-0.15, 0), w, 0.22 * w, fc=col))
        inset.add_patch(Ellipse((-0.15, 0), 0.15, 0.15, fc="white"))
        inset.add_patch(Ellipse((0.28, -0.025), 0.48, 0.52, fc=INK))
        inset.annotate(
            "",
            xy=(0.77, 0.28),
            xytext=(-0.3, 0.28),
            arrowprops=dict(arrowstyle="->", color=INK),
        )
        inset.text(
            0, -0.46, "Eclipse schematic", ha="center", fontsize=8.5, color=MUTED
        )

        title(
            b,
            "B    More light escapes at the center",
            "Same eruption  ·  profiles averaged over the five levels",
        )
        times = PH * p * 1440
        for q, color, lbl in [(up, ORANGE, "Rising"), (down, TEAL, "Fading")]:
            # Compare deficits relative to the local shoulder, then average.
            vals = -q[:, 1:] * 100
            avg = vals.mean(axis=0)
            b.plot(times, avg, color=color, lw=2.25, label=lbl)
            sel = slice(1, -1, 4)
            b.errorbar(
                times[sel],
                avg[sel],
                yerr=np.std(vals, axis=0, ddof=1)[sel],
                color=color,
                fmt="o",
                mfc="white",
                ms=4,
                capsize=2,
                elinewidth=0.85,
            )
        b.plot(
            times,
            -100 * m[3],
            ls="--",
            lw=1.5,
            c=INK,
            label="Fading × scale + time shift",
        )
        b.plot(
            times,
            -100 * fixed,
            ls=":",
            lw=2.1,
            c=BLUE,
            label="Fading broadened as in S6",
        )
        b.set(
            xlabel="Minutes from eclipse center",
            ylabel="Light relative to shoulder  (% of peak rise)",
            ylim=(-53, 5),
            xlim=(-13, 13),
        )
        b.legend(
            ncol=2,
            loc="lower center",
            fontsize=8.8,
            columnspacing=1.2,
            handlelength=2,
            borderpad=0.1,
        )
        title(
            c,
            "C    The width difference repeats",
            "Rise minus decline  ·  whiskers include six analysis variations",
        )
        order = SHORT + [65, 93]
        z = df[(df.star == "Z") & df.sector.isin(order)].set_index("sector")
        c.axvspan(4.5, 6.5, color="#f1f3f6")
        c.axhline(0, lw=0.9, color=INK)
        for j, s in enumerate(order):
            w = z.loc[s, "width_s"]
            var = [w, *stress(*unpack(d, s), s)]
            lo, hi = min(var), max(var)
            k = TEAL if s in SHORT else MUTED
            c.errorbar(
                j,
                w,
                yerr=[[w - lo], [hi - w]],
                fmt="o",
                ms=7,
                capsize=5,
                lw=1.5,
                color=k,
                mfc=k if s in SHORT else "white",
            )
            c.text(j, hi + 8, f"{w:.0f}", ha="center", fontsize=9.5, color=k)
        c.set(
            xticks=range(7),
            xticklabels=[
                "S6\ncontrol",
                "S30",
                "S33",
                "S39",
                "S63\nfull frame",
                "S65\nlong",
                "S93\npartial",
            ],
            ylabel="Extra equivalent width on rise (seconds)",
            xlim=(-0.5, 6.5),
            ylim=(-29, 225),
        )
        c.text(
            0.04,
            0.16,
            "Five short eruptions",
            transform=c.transAxes,
            color=TEAL,
            fontsize=10,
        )
        title(
            e,
            "D    EX Draconis shows a smaller loop",
            "Eclipse depth on rise minus depth on decline, at equal light",
        )
        e.axhline(0, lw=1, c=INK)
        e.axvspan(72, 87, color="#EDF3FA", zorder=-1)
        sel = df[df.H.notna()]
        for _, r in sel.iterrows():
            k = ORANGE if r.star == "Z" else BLUE
            filled = r.complete and (r.star == "EX" or r.days < 4)
            if r.H > 0.08:
                e.annotate(
                    f"S{int(r.sector)}  +{r.H*100:.1f}",
                    xy=(r.sector, 7.9),
                    xytext=(r.sector - 15, 5.4),
                    fontsize=8.7,
                    color=k,
                    arrowprops=dict(arrowstyle="->", color=k),
                )
                continue
            e.scatter(
                r.sector,
                100 * r.H,
                s=38,
                marker="o" if r.star == "Z" else "s",
                color=k,
                facecolor=k if filled else "white",
                lw=1.35,
            )
        e.text(79, -6.6, "Later EX\nsectors", fontsize=9, color=MUTED, ha="center")
        e.set(
            xlim=(0, 99),
            ylim=(-15.5, 8.2),
            xlabel="TESS sector",
            ylabel="Core contrast  (% of peak rise)",
        )
        e.legend(
            handles=[
                Line2D([0], [0], marker="o", ls="none", color=ORANGE, label="Z Cha"),
                Line2D([0], [0], marker="s", ls="none", color=BLUE, label="EX Dra"),
            ],
            loc="upper left",
            ncol=2,
            fontsize=9.5,
            borderaxespad=0.14,
            columnspacing=0.95,
            handletextpad=0.15,
        )
    fig.text(
        0.037,
        0.031,
        "B   Bars show scatter across levels, not independent errors.     C   Width is blocked light integrated over time divided by depth.     D   Open symbols mark long Z events or poor coverage.",
        fontsize=9.2,
        color=MUTED,
    )
    fig.savefig(ROOT / "eclipses.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    show()
