"""Two MIRI visits, full confusion matrix and motion alternatives."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy.ndimage import gaussian_filter1d, map_coordinates

from assess import trial
from patterns import ANGLE, MAIN, RADIUS, data
from verify import inputs

ink = "#142c40"
quiet = "#475e72"
blue = "#1567a5"
green = "#007664"
orange = "#bd4a17"
grey = "#85939d"
mpl.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#aec0c8",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": quiet,
        "ytick.color": quiet,
        "legend.frameon": False,
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
    }
)


def photo(ax, z, t, step, date):
    im = data(z, "f770w")[0][0]
    # Same radial high pass and display stretch in both panels.
    disp = np.arcsinh(
        2 * (im - gaussian_filter1d(im, 12, axis=0)) * (RADIUS[:, None] / 20) ** 3
    )
    x, y = np.meshgrid(np.linspace(-8.7, 8.7, 720), np.linspace(7.3, 27.7, 845))
    r = np.hypot(x, y)
    theta = np.rad2deg(np.arctan2(-x, y)) + 220
    pixels = map_coordinates(
        disp,
        [(r - 4.5) / 0.05, (theta - 200) / 0.2],
        order=1,
        mode="constant",
        cval=np.nan,
    )
    ax.set_facecolor("#111728")
    ax.imshow(
        pixels,
        extent=(-8.7, 8.7, 7.3, 27.7),
        origin="lower",
        cmap=mpl.colormaps["magma"].with_extremes(bad="#111728"),
        vmin=-1.45,
        vmax=3.3,
        aspect="equal",
        interpolation="bilinear",
    )
    for sign in [-1, 1]:
        ax.plot(
            [0, sign * 8],
            [0, 8 / np.tan(np.deg2rad(15))],
            lw=0.9,
            ls=(0, (3, 3)),
            c="white",
            alpha=0.75,
        )
    for j, rad in enumerate(t):
        idx = 175
        ax.text(
            -(rad[idx] + step) * np.sin(np.deg2rad(15)) - 0.35,
            (rad[idx] + step) * np.cos(np.deg2rad(15)),
            str(j + 4),
            ha="right",
            va="center",
            color="white",
            fontsize=9,
            weight="bold",
            bbox={"fc": "#111728", "ec": "none", "alpha": 0.65, "pad": 0.5},
        )
    ax.scatter(
        [-25.4 * np.sin(np.deg2rad(4.7))],
        [25.4 * np.cos(np.deg2rad(4.7))],
        facecolor="none",
        edgecolor="#6dffeb",
        s=95,
        lw=1.25,
    )
    ax.text(
        0.04,
        0.965,
        date,
        transform=ax.transAxes,
        color="white",
        fontsize=10,
        weight="bold",
        va="top",
    )
    for pa, cardinal in [(0, "N"), (90, "E")]:
        phi = np.deg2rad(pa - 220)
        direction = np.array([-np.sin(phi), np.cos(phi)])
        origin = np.array([-6.44, 10.16])
        ax.annotate(
            "",
            xy=origin + 1.8 * direction,
            xytext=origin,
            arrowprops=dict(arrowstyle="->", lw=1.4, color="white"),
        )
        ax.text(
            *(origin + 2.37 * direction),
            cardinal,
            fontsize=9,
            color="white",
            va="center",
            ha="center",
        )
    ax.plot([4.7, 7.7], [8.55, 8.55], lw=2, c="white")
    ax.text(6.2, 8.85, "3″", color="white", ha="center", fontsize=9)
    ax.set(xlim=(-8.7, 8.7), ylim=(7.3, 27.7))
    ax.set_axis_off()


def matrix(ax, r):
    a = r["table"]
    img = ax.imshow(a, cmap="RdBu", vmin=-1, vmax=1)
    for i, row in enumerate(a):
        for j, k in enumerate(row):
            ax.text(
                j,
                i,
                f"{k:.2f}".replace("-", "−"),
                color="white" if k > 0.62 else ink,
                ha="center",
                va="center",
                fontsize=9.8,
                weight="bold" if j == row.argmax() else "normal",
            )
        ax.add_patch(
            Rectangle(
                (row.argmax() - 0.48, i - 0.48),
                0.96,
                0.96,
                fc="none",
                ec=orange if row.argmax() != i else ink,
                lw=2,
            )
        )
    ax.set(
        xticks=range(7),
        yticks=range(7),
        xticklabels=r["numbers"],
        yticklabels=r["numbers"],
        xlabel="Shell observed in 2023",
        ylabel="Shell predicted from 2022",
    )
    ax.tick_params(length=0, pad=5)
    return img


def traces(ax, r, index, other):
    i = index - 3
    u = r["left"][i] * 100
    p = r["right"][i] * 100
    q = r["right"][other - 3] * 100
    ax.axhline(0, c="#b4c3c8", lw=0.75)
    ax.fill_between(ANGLE, -13, 13, where=~np.isfinite(u + p), color="#e6eaf0", lw=0)
    ax.plot(ANGLE, q, c=orange, lw=1.5, ls="--", label=f"2023 · shell {other}")
    ax.plot(ANGLE, u, c=ink, lw=2.25, label=f"2022 · shell {index}")
    ax.plot(ANGLE, p, c="#00a28c", lw=1.6, label=f"2023 · shell {index}")
    ax.set(xlim=(205, 235), ylim=(-13, 13), yticks=[-10, 0, 10])
    ax.set_ylabel("Residual (%)")
    ax.legend(
        ncol=3,
        loc="upper right",
        bbox_to_anchor=(1.01, 1.28),
        fontsize=9,
        handlelength=2.15,
        columnspacing=1.1,
    )
    ax.text(0, 1.072, f"Shell {index}", weight="bold", transform=ax.transAxes)
    ax.text(
        0.99,
        0.09,
        f"same  {r['table'][index - 4, index - 4]:.2f}     other  {r['table'][index - 4, other - 4]:.2f}",
        transform=ax.transAxes,
        ha="right",
        fontsize=9,
        color=quiet,
    )
    if index == 8:
        ax.tick_params(labelbottom=False)
    else:
        ax.set_xlabel("Position angle east of north (degrees)")


def drift(ax, a, b, o):
    ax.axvline(0, ls=":", lw=1.3, c=quiet)
    ax.axvline(a["shift"], ls="--", lw=1.2, c=green)
    ax.axhline(0, c="#cbd5da", lw=0.7)
    ax.text(-0.02, 1.105, "fixed", ha="right", fontsize=9, color=quiet)
    ax.text(
        a["shift"] + 0.02, 1.105, "dust forecast", ha="left", fontsize=9, color=green
    )
    for r, val, c, name, ls in [
        (a, a["move"], ink, "7.7 µm · median", "-"),
        (b, b["move"], green, "15 µm · median", "--"),
        (a, a["corr"][:, -1], orange, "7.7 µm · shell 10", "-"),
        (o, o["move"], grey, "7.7 µm · opposite", ":"),
    ]:
        ax.plot(r["grid"], val, c=c, label=name, lw=2.1, ls=ls)
    ax.set(
        xlim=(-0.4, 0.9),
        ylim=(-1.0, 1.23),
        xlabel="Outward shift from 2022 to 2023 (arcsec)",
        ylabel="2D patch correlation",
    )
    ax.legend(
        loc="lower center",
        frameon=True,
        facecolor="white",
        framealpha=0.95,
        edgecolor="none",
        ncol=2,
        columnspacing=1.0,
        handlelength=1.8,
        fontsize=8.8,
    )


def main():
    x, y, f = inputs()
    a = trial(x, y, f)
    b = trial(x, y, f, band="f1500w")
    o = trial(x, y, f, opp=True)
    fig = plt.figure(figsize=(13.6, 11.5), facecolor="white")

    def heading(xx, yy, s):
        fig.text(xx, yy, s, fontsize=13, weight="bold")

    fig.text(
        0.044,
        0.953,
        "WR 140    /    Can you recognize a dust shell a year later?",
        weight="bold",
        fontsize=21,
    )
    fig.text(
        0.045,
        0.921,
        "The 205–220° flank carries most of the shell matches. A different age or changing illumination could hide a repeating pattern.",
        fontsize=11.3,
        color=quiet,
    )
    heading(0.045, 0.873, "A    The southwest arcs at 7.7 µm")
    heading(0.634, 0.873, "B    Which shell matches best?")
    for left, z, step, date in [
        (0.044, x, 0, "27 Jul 2022"),
        (0.321, y, a["shift"], "9 Sep 2023"),
    ]:
        photo(fig.add_axes([left, 0.474, 0.272, 0.38]), z, f["trace"][MAIN], step, date)
    im = matrix(fig.add_axes([0.643, 0.521, 0.282, 0.333]), a)
    cb = fig.colorbar(
        im, cax=fig.add_axes([0.942, 0.521, 0.011, 0.333]), ticks=[-1, -0.5, 0, 0.5, 1]
    )
    cb.ax.tick_params(labelsize=9)
    fig.text(
        0.045,
        0.453,
        "Outward is up along 220°. Dashed rays mark 205–235°. Both views use the same",
        fontsize=9.5,
        color=quiet,
    )
    fig.text(
        0.045,
        0.435,
        "radial contrast stretch. The circle marks a stationary patch in shell 10.",
        fontsize=9.5,
        color=quiet,
    )
    fig.text(
        0.635,
        0.453,
        "Boxes mark each row’s strongest correlation.",
        fontsize=9.5,
        color=quiet,
    )
    fig.text(
        0.635,
        0.435,
        "Only shell 5 matched a different shell more closely.",
        fontsize=9.5,
        color=orange,
    )
    heading(0.045, 0.387, "C    A strong match and the one miss")
    heading(0.635, 0.387, "D    How far do the patches shift?")
    traces(fig.add_axes([0.091, 0.236, 0.49, 0.112]), a, 8, 7)
    traces(fig.add_axes([0.091, 0.084, 0.49, 0.112]), a, 5, 8)
    drift(fig.add_axes([0.674, 0.084, 0.286, 0.264]), a, b, o)
    fig.text(
        0.045,
        0.019,
        "Gray strips mark missing angles for the same-shell comparison. Profiles are filtered image samples. Panel D includes the common radial shape.",
        color=quiet,
        fontsize=9.7,
    )
    fig.savefig("shells.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    main()
