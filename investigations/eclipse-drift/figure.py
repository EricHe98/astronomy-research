"""Generate the timing comparison from the same archive as verify.py."""

from verify import inputs, run, ROOT
from timing import EPH, DAY, windows, start, profile
from forecast import project
from contrasts import summary, table, envelope, earlier104, sensitivities
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import Circle

INK = "#152e48"
MUTED = "#536b82"
ORANGE = "#b5481a"
BLUE = "#1863a2"
TEAL = "#00796d"
GRID = "#dce6ec"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.labelcolor": INK,
        "text.color": INK,
        "font.family": "DejaVu Sans",
        "axes.titlepad": 11,
    }
)


def panel(ax, label, txt):
    ax.set_title(label + "   " + txt, loc="left", fontweight="bold", fontsize=12)
    ax.grid(axis="y", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9)


def ingress(ax, star, r, shape, data, last):
    k = r[last]
    pred, err, *_ = project(star, r, k["epoch"])
    ep, off = start(last)
    x, n, y, w = windows(data[last], ep)
    # Data loss normalized to the fitted depth. Show ingress only,
    # in coordinates of the early linear prediction.
    width, ing = shape[star]
    t = x + off - pred["linear"] + width / 2
    depth = k["depth"]
    delay = k["time"] - pred["linear"]
    s = np.linspace(-185, 185, 400)

    def model(center):
        return 1 - profile(s - width / 2 - center, 120, width, ing)

    ax.plot(s, model(0), "--", color=ORANGE, lw=1.8)
    ax.fill_between(s, model(-err), model(err), color=ORANGE, alpha=0.15)
    ax.plot(s, model(delay), color=TEAL, lw=2)
    ax.fill_between(
        s, model(delay - k["err"]), model(delay + k["err"]), color=TEAL, alpha=0.15
    )
    for b in np.arange(-180, 180, 20):
        i = (t >= b) & (t < b + 20)
        if i.sum() < 3:
            continue
        yy = 1 - y[i] / depth
        ax.errorbar(
            np.median(t[i]),
            np.median(yy),
            yerr=1.253 * 1.4826 * np.median(abs(yy - np.median(yy))) / np.sqrt(len(yy)),
            fmt="o",
            ms=4,
            mec="white",
            mew=0.5,
            color=INK,
            elinewidth=1,
            zorder=4,
        )
    ax.set_xlim(-180, 180)
    ax.set_ylim(-0.18, 1.31)
    ax.set_yticks([0, 0.5, 1], ["In eclipse", "50%", "Outside"])
    ax.set_xticks([-160, -80, 0, 80, 160])
    ax.set_xlabel("Seconds from the predicted halfway point of ingress")
    ax.text(
        0.975,
        0.995,
        f"{abs(delay):.0f} s " + ("early" if delay < 0 else "late"),
        ha="right",
        va="top",
        transform=ax.transAxes,
        color=TEAL,
        fontsize=14,
        weight="bold",
    )
    ax.text(0.02, 0.092, f'{k["n"]} eclipses', color=MUTED, transform=ax.transAxes)


def times(ax, star, r, ep):
    t0, p = EPH[star]

    def year(e):
        return 2000 + (t0 + 5455 + e * p) / 365.25

    def relative(e, t):
        return t - project(star, r, np.asarray(e))[0]["linear"]

    z = np.linspace(ep[0] - 120, ep[-1] + 260, 400)
    _, err, *_ = project(star, r, z)
    ax.fill_between(year(z), -err, err, color=ORANGE, alpha=0.13)
    ax.axhline(0, color=ORANGE, ls="--", lw=1.5)
    d = table()
    ground = d[(d.star == star) & (d.paper != "Han18")]
    for a in ground.itertuples():
        h = relative(a.epoch, a.time)
        if h > 60:
            ax.scatter(year(a.epoch), 49, marker="^", s=32, c=BLUE)
            ax.text(
                year(a.epoch), 38, f"+{h:.0f} s", color=BLUE, ha="center", fontsize=9
            )
        else:
            ax.errorbar(
                year(a.epoch),
                h,
                a.err_s,
                fmt="o",
                ms=4.5,
                mfc="white",
                mec=BLUE,
                ecolor=BLUE,
                alpha=0.7,
                elinewidth=0.9,
                zorder=2,
            )
    for name, k in r.items():
        if not name.startswith(star) or name.endswith(("q", "f")):
            continue
        col = TEAL if name in ["DE76", "RR97"] else INK
        ax.errorbar(
            year(k["epoch"]),
            relative(k["epoch"], k["time"]),
            k["err"],
            fmt="s",
            ms=6,
            mfc=col,
            mec="white",
            color=col,
            mew=0.5,
            elinewidth=1.8,
            capsize=3,
            zorder=5,
        )
    if star == "RR":
        k = r["RR98q"]
        ax.errorbar(
            year(k["epoch"]),
            relative(k["epoch"], k["time"]),
            k["err"],
            fmt="D",
            ms=4,
            mfc="white",
            color=TEAL,
            elinewidth=1,
        )
        ax.text(
            0.97,
            0.79,
            "S98 QLP",
            transform=ax.transAxes,
            ha="right",
            color=TEAL,
            fontsize=8.5,
        )
    ax.set_xlim(2018.5, 2025.15) if star == "DE" else ax.set_xlim(2018.25, 2026.36)
    ax.set_ylim(-51, 62)
    ax.set_ylabel("Seconds late (+) or early (−)")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))
    ax.ticklabel_format(style="plain", axis="x", useOffset=False)


def periods(ax, star, ep, slope, err, m, r):
    ranges = envelope(star, ep)
    rows = [("Constant period", None)] + (
        [("Han decay", "decay"), ("Han + planet", "Han"), ("Pulley 2022", "Pulley22")]
        if star == "DE"
        else [("Pulley 2025", "Pulley"), ("One planet", "one"), ("Two planets", "two")]
    )
    ax.axvline(0, color="#8594a5", lw=0.9, zorder=0)
    for i, (desc, key) in enumerate(rows):
        ax.text(-21.5, i, desc, ha="right", va="center", fontsize=9.5)
        if key:
            ax.plot(
                ranges[key],
                [i, i],
                color=BLUE,
                lw=3,
                alpha=0.55,
                solid_capstyle="round",
            )
        ax.scatter(
            m[key] if key else 0,
            i,
            marker="o",
            s=34,
            c=BLUE,
            zorder=3,
            edgecolor="white",
            linewidth=0.6,
        )
    ax.text(-21.5, 4, "TESS", ha="right", va="center", weight="bold", color=TEAL)
    ax.errorbar(
        slope, 4, xerr=err, fmt="s", ms=6, color=TEAL, elinewidth=2.5, capsize=4
    )
    ax.text(
        slope + (err + 1.25) * (1 if slope < 0 else -1),
        4,
        f"{slope:+.1f} ± {err:.1f}",
        ha="left" if slope < 0 else "right",
        va="center",
        color=TEAL,
        weight="bold",
    )
    ax.set_xlim(-21, 13)
    if star == "DE":
        val, _, unc = earlier104(ep)
        key = "Earlier TESS"
    else:
        val, unc = slope, sensitivities(star, r)
        key = "Clock stress"
    ax.text(-21.5, 5, key, ha="right", va="center", fontsize=9.5, color=MUTED)
    ax.errorbar(
        val,
        5,
        xerr=unc,
        fmt="s",
        mfc="white",
        ms=6,
        color=MUTED,
        elinewidth=1.6,
        capsize=4,
    )
    ax.text(
        val + (unc + 1.25) * (1 if val < 0 else -1),
        5,
        f"{val:+.1f} ± {unc:.1f}",
        ha="left" if val < 0 else "right",
        va="center",
        color=MUTED,
    )
    ax.set_ylim(5.62, -0.6)
    ax.set_yticks([])
    ax.set_xticks([-20, -15, -10, -5, 0, 5, 10])
    ax.grid(axis="x", color=GRID, lw=0.75)
    ax.set_xlabel("Change in mean eclipse interval (milliseconds)")


def main():
    data = inputs()
    r, shape = run(data)
    fig = plt.figure(figsize=(13, 11), facecolor="white")
    gs = fig.add_gridspec(
        3,
        2,
        height_ratios=[1, 1.14, 0.88],
        left=0.132,
        right=0.967,
        bottom=0.095,
        top=0.839,
        hspace=0.54,
        wspace=0.38,
    )
    fig.text(
        0.055,
        0.956,
        "RR Cae’s eclipses arrived 46 seconds late",
        weight="bold",
        fontsize=22,
    )
    # The small diagram shows ingress, not a resolved image or a scale model.
    icon = fig.add_axes([0.836, 0.93, 0.136, 0.065])
    icon.set(xlim=(-0.8, 2.8), ylim=(-0.95, 0.95), aspect="equal")
    icon.axis("off")
    icon.add_patch(Circle((0.03, 0), 0.23, fc="#9bccea", ec=BLUE, lw=1))
    icon.add_patch(Circle((0.94, 0), 0.8, fc=INK, ec="none"))
    icon.annotate(
        "",
        xy=(0.1, -0.57),
        xytext=(-0.68, -0.57),
        arrowprops=dict(arrowstyle="->", color=TEAL),
    )
    icon.text(1.9, 0, "Eclipse\nbegins", fontsize=8, color=MUTED, va="center")
    fig.text(
        0.055,
        0.919,
        "DE CVn, previously measured with these same data, provides a comparison in the opposite direction.",
        fontsize=12,
        color=MUTED,
    )
    handles = [
        Line2D([], [], marker="s", color=INK, ls="None"),
        Line2D([], [], color=TEAL, lw=2, marker="s"),
        Line2D([], [], color=ORANGE, ls="--"),
        Line2D([], [], color=BLUE, marker="o", mfc="white", ls="None"),
    ]
    fig.legend(
        handles,
        [
            "TESS measurements",
            "Late season and fit",
            "Early constant period ± 1 working error",
            "Ground timings",
        ],
        loc="center",
        bbox_to_anchor=(0.5, 0.88),
        ncol=4,
        frameon=False,
        fontsize=10,
    )
    for j, (star, name, last) in enumerate(
        [("DE", "DE CVn", "DE76"), ("RR", "RR Cae", "RR97")]
    ):
        ep, obs, s, slope, err, m, _ = summary(star, r, False)
        ax = fig.add_subplot(gs[0, j])
        panel(
            ax, "AB"[j], name + "   ·   " + ("March 2024" if j == 0 else "Sep–Nov 2025")
        )
        ingress(ax, star, r, shape, data, last)
        ax = fig.add_subplot(gs[1, j])
        panel(ax, "CD"[j], name + "   ·   timing against the early clock")
        times(ax, star, r, ep)
        ax = fig.add_subplot(gs[2, j])
        panel(
            ax,
            "EF"[j],
            name + "   ·   " + ("shorter intervals" if j == 0 else "longer intervals"),
        )
        periods(ax, star, ep, slope, err, m, r)
    fig.text(
        0.055,
        0.025,
        "Blue bars vary published parameters separately. Open squares reuse the same data with the earlier DE analysis or larger RR timing errors.",
        fontsize=9.5,
        color=MUTED,
    )
    fig.savefig(ROOT / "eclipses.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    main()
