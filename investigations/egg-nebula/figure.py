"""Build the evidence figure with the same systematic scales as the verifier."""

from calibration import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import contextlib, io

ink = "#152f43"
blue = "#0867a3"
green = "#03796c"
rust = "#bd4f25"
pale = "#e4e9ee"


def panel(ax, name, txt):
    ax.set_title(name + "   " + txt, loc="left", fontsize=13.5, weight="bold", pad=16)


def build():
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.titlecolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.edgecolor": "#b7c4ce",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.family": "DejaVu Sans",
        }
    )
    f = plt.figure(figsize=(13.5, 9.65))
    f.text(
        0.054,
        0.951,
        "How fast are the Egg Nebula’s rings moving?",
        fontsize=23,
        weight="bold",
    )
    f.text(
        0.054,
        0.913,
        "Separate pairs of Hubble images show the same outward drift. The faint waist leaves room for faster edges.",
        fontsize=13,
    )
    d = load()
    stars = pd.read_csv(ROOT / "stars.csv")
    results = []
    for i, (a, b) in enumerate(KEYS):
        s = align_test(stars[stars.pair == a + "-" + b])
        with contextlib.redirect_stdout(io.StringIO()):
            results.append(systematics(d, i, s))
    field = f.add_axes([0.048, 0.463, 0.314, 0.392])
    panel(field, "A", "Dust in scattered light")
    cmap = plt.get_cmap("magma").copy()
    cmap.set_bad("#091220")
    m = d["map14"]
    field.imshow(
        np.ma.masked_equal(m, 0),
        extent=[-22.44, 22.44, -22.44, 22.44],
        origin="lower",
        cmap=cmap,
        vmin=0,
        vmax=255,
    )
    field.set(xticks=[], yticks=[])
    for r in (8, 12, 16):
        field.add_patch(
            Circle((0, 0), r, fill=False, color="#a5f4fe", alpha=0.8, lw=0.85, ls="--")
        )
    field.text(
        -21.2,
        20,
        "2014  ·  F606W",
        color="white",
        weight="bold",
        va="top",
        bbox=dict(facecolor=ink, ec="none", alpha=0.76),
    )
    field.text(
        21.2, 20, "N ↑   E ←", color="white", ha="right", va="top", weight="bold"
    )
    field.plot([-20, -15], [-19, -19], color="white", lw=2.1)
    field.text(-17.5, -18, "5″", color="white", ha="center")
    field.annotate(
        "gap",
        xy=(14, 5),
        xytext=(18, 11),
        color="white",
        ha="center",
        arrowprops=dict(arrowstyle="->", color="white"),
    )
    field.text(
        20,
        -20,
        "8, 12, 16″",
        ha="right",
        color="#a5f4fe",
        weight="bold",
        bbox=dict(facecolor="#091220", ec="none", alpha=0.74),
    )
    field.plot(0, 0, "+", color="#bafaff", ms=8)
    ax = f.add_axes([0.467, 0.509, 0.495, 0.338])
    panel(ax, "B", "Ring displacement  ·  8–16″ from the star")
    ax.set(
        xlim=(-11, 253),
        ylim=(-0.6, 1.66),
        yticks=[],
        xticks=np.arange(0, 251, 50),
        xlabel="Outward shift (milliarcseconds)",
    )
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=pale, zorder=-5)
    ax.axvline(0, color=ink, lw=1)
    for i, (a, b) in enumerate(KEYS):
        est, floor, t, p = results[i]
        color = [blue, green][i]
        dt = epoch(b) - epoch(a)
        y = 1 - i
        ax.text(
            -0.035,
            (y + 0.6) / 2.26,
            "20" + a + "–" + b + "\n" + ["Training", "Reserved"][i],
            transform=ax.transAxes,
            ha="right",
            va="center",
            color=color,
            weight="bold",
        )
        # All qualifying opposed sectors ordered by PA within the two bands.
        for j, low in enumerate(MATCH):
            s = p[p.valid & (p.low == low)]
            ax.scatter(
                s.speed * dt,
                y + 0.11 + 0.11 * j + 0.08 * s.pa / 180,
                s=13,
                marker=["o", "s"][j],
                color=color,
                alpha=0.55,
                edgecolors="none",
            )
        ax.errorbar(
            est[3] * dt,
            y,
            xerr=floor[3] * dt,
            fmt="o",
            ms=8,
            capsize=5,
            lw=2.3,
            color=color,
            zorder=6,
        )
        ax.text(
            est[3] * dt,
            y - 0.115,
            f"{est[3]*dt:.0f} ± {floor[3]*dt:.0f}",
            color=color,
            ha="center",
            va="top",
            weight="bold",
            fontsize=11,
        )
        for rate, marker, c in [
            (5.28, "^", ink),
            (10.53, "D", rust),
            (12 * 9 / 6.65, "s", "#8c629e"),
        ]:
            ax.plot(
                rate * dt,
                y - 0.365,
                marker,
                mfc="white",
                mec=c,
                ms=7,
                mew=1.65,
                clip_on=False,
            )
        if i:
            x = results[0][0][3] * dt
            ax.annotate(
                f"Forecast  {x:.0f}",
                xy=(x, y + 0.05),
                xytext=(107, y + 0.22),
                arrowprops=dict(arrowstyle="->", color=ink),
                weight="bold",
            )
    ax.plot([-10, 248], [0.485, 0.485], lw=1, color=pale)
    handles = [
        Line2D(
            [], [], linestyle="", marker=m, ms=7, mew=1.6, mfc="white", mec=c, label=l
        )
        for m, c, l in [
            ("^", ink, "Ueta beams"),
            ("D", rust, "Balick shift"),
            ("s", "#8c629e", "Balick stretch at 12″"),
        ]
    ]
    ax.legend(
        handles=handles,
        loc="upper center",
        frameon=False,
        fontsize=9.7,
        bbox_to_anchor=(0.54, 1.05),
        ncol=3,
        columnspacing=1.3,
        handletextpad=0.4,
    )
    ax = f.add_axes([0.082, 0.163, 0.435, 0.197])
    panel(ax, "C", "Which directions can we measure?")
    allv = []
    for i, (est, floor, t, p) in enumerate(results):
        arr = p.speed.where(p.valid).values.reshape(4, 18)[1:]
        allv.extend(arr)
        if i == 0:
            allv.append(np.full(18, np.nan))
    cm = LinearSegmentedColormap.from_list(
        "rate", ["#293e8b", "#48a4c0", "#e7edcc", "#eca741", "#8c311f"]
    )
    cm.set_bad("#e1e6eb")
    v = np.array(allv)
    im = ax.pcolormesh(
        np.arange(0, 181, 10),
        np.arange(8),
        v,
        cmap=cm,
        vmin=2,
        vmax=10,
        edgecolor="white",
        linewidth=1.2,
    )
    ax.axhspan(3, 4, color="white")
    ax.set(
        xlim=(0, 180),
        ylim=(7, 0),
        xticks=np.arange(0, 181, 30),
        yticks=np.r_[0.5:3:1, 4.5:7:1],
        yticklabels=["8–12″", "12–16″", "16–20″"] * 2,
        xlabel="Position angle of one side of each pair (degrees)",
    )
    ax.tick_params(length=0, pad=5)
    for j, txt in enumerate(["02–16", "14–24"]):
        ax.text(
            -0.096,
            [0.79, 0.21][j],
            txt,
            rotation=90,
            transform=ax.transAxes,
            va="center",
            ha="center",
            weight="bold",
            color=[blue, green][j],
        )
    for x in (70, 140):
        ax.axvline(x, color=ink, ls=":", lw=1)
    ax.text(105, 3.51, "waist", va="center", ha="center", fontsize=9.5, weight="bold")
    cbar = f.colorbar(
        im,
        cax=f.add_axes([0.087, 0.068, 0.195, 0.012]),
        orientation="horizontal",
        ticks=[2, 4, 6, 8, 10],
        extend="min",
    )
    cbar.ax.tick_params(labelsize=9)
    f.text(0.295, 0.065, "mas/yr     Gray = failed screen", fontsize=10)
    ax = f.add_axes([0.637, 0.132, 0.32, 0.228])
    panel(ax, "D", "Is the waist faster?")
    ax.axvspan(4, 6, color="#fcefe5")
    ax.axvline(4, color=rust, ls="--")
    ax.axvline(0, color=ink, lw=1.3)
    for j, ((est, h, t, p), c) in enumerate(zip(results, [blue, green])):
        y = 1 - j
        ax.errorbar(est[2], y, xerr=h[2], fmt="o", color=c, ms=8, lw=2.6, capsize=5)
        ax.text(
            est[2],
            y + 0.2,
            f"{est[2]:+.2f} ± {h[2]:.2f}",
            color=c,
            ha="center",
            weight="bold",
            bbox=dict(fc="white", ec="none", pad=1),
        )
    ax.text(
        5,
        0.49,
        "Strong\ngradient",
        ha="center",
        va="center",
        color=rust,
        fontsize=10,
        weight="bold",
    )
    ax.set(
        xlim=(-4, 6),
        ylim=(-0.47, 1.55),
        yticks=[1, 0],
        yticklabels=["2002–16", "2014–24"],
        xlabel="Waist minus beam speed (mas/yr)",
    )
    ax.grid(axis="x", color=pale, lw=0.65)
    ax.spines["left"].set_visible(False)
    f.text(
        0.60,
        0.043,
        "Bars show the largest working error scale, including systematics.",
        fontsize=10,
    )
    f.savefig(ROOT / "rings.png", dpi=180, facecolor="white")
    plt.close(f)


if __name__ == "__main__":
    build()
