"""TW Hya disk images and direction tests from the same samples as verify.py."""

import matplotlib

matplotlib.use("Agg")
import numpy as np
from matplotlib import patheffects as pe
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
from scipy.ndimage import map_coordinates

from compare import EPOCHS, directions, forecast, stacks, variants
from measure import by_roll, combine, load, reduce
from stis import DIST, PA, SCALE, N, X, Y, median, residual, smooth
from webb import profile

INK = "#10293a"
SEA = "#006c79"
GOLD = "#965300"
VIOLET = "#73559b"
RED = "#ba4427"
GRAY = "#556677"
BLUE = "#10233c"
RING = 88 / DIST / SCALE
PALETTE = LinearSegmentedColormap.from_list(
    "cloud",
    ["#0c1a2c", "#1a3d5c", "#2a667b", "#60a29d", "#fbda95", "#ff9f51", "#ffede3"],
)


def field(rows):
    # For visualization only, place all valid pixels on the same north-up grid.
    # Rotate signal and validity together and mask the core and chip edges.
    values = []
    r = np.hypot(X, Y)
    for m in rows:
        x, y = m["fit"][:2]
        ar = residual(m["raw"], m["ref"], m["fit"], bar=m["bar"])
        c, s = np.cos(np.deg2rad(m["pa"])), np.sin(np.deg2rad(m["pa"]))
        uv = [N + y - X * s + Y * c, N + x + X * c + Y * s]
        w = map_coordinates(np.isfinite(ar).astype(float), uv, order=1)
        z = map_coordinates(np.nan_to_num(ar), uv, order=1) * r**2 / np.maximum(w, 0.01)
        z[(w < 0.7) | (r < 12) | (r > 54)] = np.nan
        values.append(z / median(z[abs(r - RING) < 2.5]))
    a = np.array(values)
    if len(a) == 12:
        a = np.concatenate([a[:3], median(a[3:].reshape(3, 3, *r.shape), 0)])
    return median(a, 0)


def panel(ax, rows, title):
    f = field(rows)
    im = ax.imshow(
        f,
        origin="lower",
        extent=[-N - 0.5, N + 0.5] * 2,
        cmap=PALETTE,
        vmin=0.25,
        vmax=1.8,
        interpolation="nearest",
    )
    ax.set_facecolor("#273343")
    ax.set(xlim=(-55, 55), ylim=(-55, 55), xticks=[], yticks=[])
    ax.set_title(title, loc="left", pad=9, weight="bold", size=11.6)
    ax.add_patch(
        Circle(
            (0, 0), RING, ec="white", fc="none", lw=0.85, ls=(0, (2.5, 3)), alpha=0.8
        )
    )
    ax.plot(0, 0, "+", color="white", ms=8, mew=1.1)
    a = np.deg2rad(236)
    for t in ([16, 23], [35, 43]):
        ax.plot(
            -np.sin(a) * np.array(t),
            np.cos(a) * np.array(t),
            lw=2.5,
            color="#fcff51",
            path_effects=[pe.withStroke(linewidth=4, foreground=INK)],
            solid_capstyle="butt",
        )
    ax.plot([-49, -49 + 1 / SCALE], [-48, -48], color="white", lw=2)
    ax.text(-49, -44, "1″", color="white", size=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return im


def axes(ax):
    ax.grid(axis="y", color="#d8e1e4", lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#a3b3b9")
    ax.tick_params(length=3, color="#a3b3b9")


def curves(ax, rows, earlier):
    axes(ax)
    p = stacks(rows, 88)
    xx = np.r_[PA[-1] - 360, PA, PA[0] + 360]

    def extend(y):
        return np.r_[y[-1], y, y[0]]

    for i in [110, 236]:
        ax.axvspan(i - 25, i + 25, color="#f6dcd4", alpha=0.6, lw=0)
        ax.axvline(i, lw=1.2, color=RED, ls=":")
        ax.text(i, 1.56, f"{i}°", ha="center", size=10, color=RED, weight="bold")
    ax.axhline(1, lw=1, color=GRAY, zorder=0)
    a, b = [extend(smooth(y)) for y in by_roll(p)]
    ax.fill_between(xx, a, b, color=SEA, alpha=0.18, lw=0)
    ax.plot(xx, extend(smooth(combine(p))), lw=2.5, color=SEA, label="Hubble · visible")
    for band, col, label, style in [
        ("F200W", GOLD, "Webb · 2.0 µm", "-"),
        ("F444W", VIOLET, "Webb · 4.4 µm", "-"),
    ]:
        v, _ = profile(band, 88)
        ax.plot(xx, extend(v), color=col, lw=1.65, ls=style, label=label)
    dt = np.mean([q["mjd"] for q in rows]) - np.mean([q["mjd"] for q in earlier])
    src = variants(earlier, 88)
    rival = [
        extend(smooth(forecast(p, dt, rate=rate)))
        for p in src
        if np.isfinite(p).all()
        for rate in (22.3, 22.7, 23.1)
    ]
    ax.fill_between(
        xx, np.min(rival, axis=0), np.max(rival, axis=0), color=INK, alpha=0.12, lw=0
    )
    ax.plot(
        xx,
        extend(smooth(forecast(src[0], dt))),
        lw=1.5,
        color=INK,
        ls="--",
        label="Single-rate model",
    )
    ax.set(
        xlim=(0, 360),
        ylim=(0.46, 1.66),
        xticks=np.arange(0, 361, 45),
        ylabel="Brightness / ring mean",
        xlabel="Sky angle east of north (degrees)",
    )
    ax.set_title(
        "E    Lin’s single-rate forecast misses the southwest",
        loc="left",
        weight="bold",
        size=13,
        pad=26,
    )
    ax.text(
        0,
        1.034,
        "2024 at 88 au   ·   Pink bands mark Lin’s projected dark sectors",
        transform=ax.transAxes,
        color=GRAY,
        size=10,
    )
    ax.legend(loc="lower left", ncol=2, frameon=False, fontsize=9.5, columnspacing=1.5)


def history(ax, jobs):
    axes(ax)
    t = np.array([np.mean([m["mjd"] for m in r]) for r in jobs.values()])
    yr = 2000 + (t - 51544.5) / 365.25
    h = np.array([directions(r) for r in jobs.values()])
    xs = np.linspace(yr[1], yr[-1], 300)
    dt = xs - yr[1]
    rot = 243 + 22.7 * dt
    unc = np.hypot(2, 0.4 * dt)
    ax.fill_between(xs, rot - unc, rot + unc, color=RED, alpha=0.22, lw=0)
    ax.plot(xs, rot, color=RED, lw=1.8)
    ax.plot(xs, [243] * len(xs), color=GRAY, ls="--", lw=1.25)
    ax.fill_between(xs, 241, 245, color=GRAY, alpha=0.12, lw=0)
    for j, (x, (ang, _, lo, hi)) in enumerate(zip(yr, h)):
        ax.errorbar(
            x,
            ang,
            yerr=[[max(10, ang - lo)], [max(10, hi - ang)]],
            fmt="o",
            ms=7,
            color=SEA,
            mfc="white" if j == 3 else SEA,
            capsize=3,
            lw=1.3,
            zorder=4,
        )
    ax.annotate(
        "Steady rotation at 22.7°/yr",
        xy=(2022.3, 381),
        xytext=(2015.1, 388),
        arrowprops={"arrowstyle": "-", "color": RED},
        color=RED,
        size=10,
    )
    ax.text(2015.2, 258, "Fixed at 243°", color=GRAY, size=10)
    ax.text(
        2015.2, 342, "Hubble   •   broad bright side", color=SEA, size=10, weight="bold"
    )
    ax.annotate(
        "One roll",
        xy=(yr[3] - 0.08, h[3, 0] - 5),
        xytext=(2019.45, 198),
        color=GRAY,
        size=9,
        arrowprops={"arrowstyle": "-", "color": GRAY},
    )
    ax.text(
        2024.53, 247, "245°", ha="left", va="center", size=10, color=SEA, weight="bold"
    )
    ax.set(
        ylabel="Bright-side direction (degrees)",
        xlabel="Year",
        xlim=(2014.65, 2025.65),
        ylim=(180, 452),
        xticks=[2015, 2017, 2019, 2021, 2023, 2025],
        yticks=[180, 240, 300, 360, 420],
        yticklabels=["180", "240", "300", "360", "420 (60)"],
    )
    ax.set_title(
        "F    The bright side returned to the southwest",
        loc="left",
        weight="bold",
        size=13,
        pad=26,
    )
    ax.text(
        0,
        1.034,
        "Old rotation law and fixed direction start at the 2016 literature value",
        transform=ax.transAxes,
        color=GRAY,
        size=9.8,
    )


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.labelsize": 11,
        }
    )
    data = load()
    jobs = {k: reduce(*data, k) for k in EPOCHS}
    fig = plt.figure(figsize=(14.2, 10.7), facecolor="#ffffff")
    fig.text(
        0.055,
        0.952,
        "TW Hydrae   /   The bright side of a planet-forming disk",
        fontsize=22.5,
        weight="bold",
    )
    fig.text(
        0.055,
        0.916,
        "Hubble saw the southwest shine again in 2024. Webb saw it too, 27 days earlier in infrared light.",
        fontsize=13,
        color=GRAY,
    )
    for j, (k, label) in enumerate(
        zip(
            ["mar16", "jun", "mar23", "mar24"],
            ["A    March 2016", "B    June 2021", "C    March 2023", "D    March 2024"],
        )
    ):
        ax = fig.add_axes([0.055 + 0.227 * j, 0.566, 0.216, 0.29])
        im = panel(ax, jobs[k], label)
        if j == 0:
            ax.text(-50, 45, "N ↑   E ←", size=10, color="white", weight="bold")
        if j == 3:
            ax.text(
                29,
                -40,
                "236°",
                size=9.6,
                color="#fcff51",
                weight="bold",
                path_effects=[pe.withStroke(linewidth=2, foreground=INK)],
            )
    fig.text(
        0.055,
        0.536,
        "Hubble / STIS    ·    dashed circle at 88 au    ·    yellow ticks at 236°    ·    gray areas masked",
        color=GRAY,
        size=10,
    )
    ca = fig.add_axes([0.756, 0.546, 0.194, 0.011])
    bar = fig.colorbar(
        im, cax=ca, orientation="horizontal", ticks=[0.25, 1, 1.8], extend="both"
    )
    bar.ax.tick_params(length=2, labelsize=8)
    bar.outline.set_visible(False)
    fig.text(
        0.853, 0.507, "Radius² × light / ring median", ha="center", size=9, color=GRAY
    )
    curves(fig.add_axes([0.074, 0.137, 0.416, 0.291]), jobs["mar24"], jobs["jun"])
    history(fig.add_axes([0.582, 0.137, 0.369, 0.291]), jobs)
    fig.text(
        0.055,
        0.053,
        "E    Teal spans both Hubble rolls. Gray spans 2021 reductions and rotation rates, with scattering fixed. Webb profiles use Lin et al. (2026).",
        size=10,
        color=GRAY,
    )
    fig.text(
        0.055,
        0.029,
        "F    Bars span reduction variants with a 10° minimum half-width. Narrow bands show formal parameter errors only. Angles continue past north at 360°.",
        size=10,
        color=GRAY,
    )
    fig.savefig("disk.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
