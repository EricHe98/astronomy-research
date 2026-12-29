"""The archived field, a direct angular shift and the held-out speed test."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from scipy.ndimage import gaussian_filter, map_coordinates

from flow import T1, T2, fit, jk, quality
from verify import R, data, other

INK = "#122c42"
SEA = "#007668"
RUST = "#b04a1b"
BLUE = "#456caa"
MUTED = "#526879"


def title(ax, txt, y=1.04):
    ax.text(
        0,
        y,
        txt,
        transform=ax.transAxes,
        color=INK,
        weight="bold",
        size=13,
        va="bottom",
    )


def axis(ax):
    ax.grid(axis="y", color="#dce6ec", lw=0.8)
    ax.set_axisbelow(True)
    for s in ["right", "top"]:
        ax.spines[s].set_visible(False)
    for s in ["left", "bottom"]:
        ax.spines[s].set_color("#aabbc5")
    ax.tick_params(colors=MUTED)


def main():
    _, p, (a, _, z), old, late, total, use, fast, fc = data()
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "axes.labelcolor": INK,
            "text.color": INK,
            "font.family": "DejaVu Sans",
        }
    )
    fig = plt.figure(figsize=(13.8, 10.45))
    fig.text(
        0.063,
        0.955,
        "E0102   /   How fast is the wreckage spreading?",
        size=23,
        weight="bold",
    )
    fig.text(
        0.064,
        0.917,
        "The 2003–13 rate predicts the 124 returned patches in 2025. The automatic search missed the earlier fast-knot benchmark.",
        size=13,
        color=MUTED,
    )
    ax = fig.add_axes([0.067, 0.512, 0.376, 0.335])
    title(ax, "A    A shell of oxygen-rich debris")
    field = np.arcsinh(gaussian_filter(np.nan_to_num(a), 0.6) / 0.017)
    ax.imshow(
        field,
        cmap="magma",
        origin="lower",
        vmin=-0.10,
        vmax=3.35,
        extent=(-31.775, 31.775, -31.775, 31.775),
    )
    ax.set(xlim=(-20.8, 20.8), ylim=(-18.0, 16.8))
    # x is west.
    ax.set_xticks([])
    ax.set_yticks([])
    ax.text(
        0.025,
        0.932,
        "2003    Hubble / ACS",
        color="white",
        transform=ax.transAxes,
        size=10.5,
        weight="bold",
    )
    ax.text(0.966, 0.93, "N ↑   E ←", color="white", ha="right", transform=ax.transAxes)
    ax.plot([-18, -13], [-15.7] * 2, color="white", lw=2)
    ax.text(-15.5, -14.8, "5″", ha="center", color="white")
    ax.scatter(*p[~use].T * 0.05, s=29, marker="x", color="#4debe9", lw=1.1)
    for j, label, offset in [(1, "1", (-3.3, 0.45)), (75, "75", (4.3, 0.25))]:
        x, y = p[j] * 0.05
        ax.add_patch(Circle((x, y), 0.66, fill=False, ec="white", lw=1.3))
        ax.annotate(
            label,
            xy=(x + 0.65 * np.sign(offset[0]), y + 0.08),
            xytext=(x + offset[0], y + offset[1]),
            color="white",
            weight="bold",
            bbox={"fc": INK, "ec": "none", "pad": 0.5, "alpha": 0.82},
            arrowprops={"arrowstyle": "-", "color": "white", "lw": 1},
        )
    fig.text(
        0.069, 0.485, "Cyan crosses mark all five failed matches.", color=MUTED, size=10
    )
    fig.text(
        0.515, 0.86, "B    One bright knot moved about 0.14″", size=13, weight="bold"
    )
    i = 1
    x, y = p[i]
    for j, (img, lab) in enumerate([(a, "2003"), (z, "2025")]):
        t = fig.add_axes([0.515 + 0.203 * j, 0.712, 0.195, 0.129])
        h = img[R + y - 9 : R + y + 10, R + x - 18 : R + x + 19]
        t.imshow(
            np.arcsinh(h / 0.05),
            extent=(-0.925, 0.925, -0.475, 0.475),
            origin="lower",
            cmap="magma",
            vmin=-0.1,
            vmax=3.32,
        )
        t.text(
            0.05,
            0.79,
            lab,
            transform=t.transAxes,
            color="white",
            weight="bold",
            size=10,
        )
        t.set_xticks([])
        t.set_yticks([])
        t.add_patch(Circle((0, 0), 0.118, fill=False, ec="white", lw=1.1, ls="--"))
        if j:
            t.add_patch(
                Circle(
                    (total.dx[i] * 0.05, total.dy[i] * 0.05),
                    0.118,
                    fill=False,
                    ec="#58fff0",
                    lw=1.4,
                )
            )
        t.plot([-0.84, -0.59], [-0.37] * 2, lw=1.4, c="white")
        t.text(-0.715, -0.295, "0.25″", size=8, c="white", ha="center")
    h = fig.add_axes([0.542, 0.534, 0.37, 0.15])
    axis(h)
    step = np.linspace(-195, 385, 800)
    u = p[i] / np.linalg.norm(p[i])
    for im, col, lab in [(a, INK, "2003"), (z, SEA, "2025")]:
        rows = p[i][:, None] + u[:, None] * step[None, :] / 50
        w = map_coordinates(np.nan_to_num(im), rows[::-1] + R, order=3)
        w = (w - w.min()) / np.ptp(w)
        if lab == "2003":
            origin = step[w.argmax()]
        h.plot(step - origin, w, color=col, lw=2, label=lab)
    h.axvline(total.r[i] * (T1 + T2) * 1000 / 1738, color=RUST, ls=":", lw=2)
    h.axvline(total.r[i] * (T1 + T2) * fc["single"][0], color=SEA, ls="--", lw=1.4)
    h.text(227, 0.83, "1,738 yr", color=RUST, size=9.5)
    h.text(115, 1.04, "Slower", color=SEA, size=9.5, ha="right")
    h.legend(loc="upper left", frameon=False, fontsize=9)
    h.set(
        xlim=(-165, 330),
        ylim=(-0.03, 1.18),
        yticks=[0, 0.5, 1],
        xlabel="Outward offset from the 2003 peak (mas)",
        ylabel="Relative intensity",
    )
    ax = fig.add_axes([0.075, 0.131, 0.39, 0.259])
    axis(ax)
    title(ax, "C    124 matched patches and 5 rejections")
    rad = np.linspace(6, 19.2)
    ax.plot(rad, rad * 1000 / 1738, color=RUST, ls=":", lw=2.4, label="1,738 yr scale")
    ax.plot(rad, rad * 1000 / 1948, color=BLUE, ls="-.", lw=1.6, label="1,948 yr scale")
    ax.plot(
        rad, rad * fc["single"][0], color=SEA, ls="--", lw=2, label="Early common rate"
    )
    for mask, col, shape in [(use & late.slow, SEA, "o"), (use & ~late.slow, INK, "^")]:
        ax.scatter(
            late.r[mask],
            late.rad[mask],
            color=col,
            s=17,
            marker=shape,
            alpha=0.65,
            lw=0,
        )
    ax.scatter(late.r[~use], late.rad[~use], color="#919aa3", marker="x", s=34)
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    ax.set(
        xlim=(5.5, 19.5),
        ylim=(-1.4, 11.5),
        xlabel="Distance from the published centre (arcsec)",
        ylabel="Outward speed (mas/yr)",
    )
    ax.text(19.1, -0.91, "●  90°–230°     ▲  elsewhere", ha="right", size=9)
    ax = fig.add_axes([0.611, 0.131, 0.305, 0.259])
    axis(ax)
    ax.text(
        -0.294,
        1.04,
        "D    Three cameras give a similar rate",
        transform=ax.transAxes,
        color=INK,
        weight="bold",
        size=13,
        va="bottom",
    )
    narrow = next(d[q] for tag, d, q in other() if tag == "narrow")
    meas = [old[quality(old)], late[use], total[use], late[use & fast], narrow]
    labs = ["2003–13", "2013–25", "2003–25", "Faster half¹", "1995–2014²"]
    for j, d in enumerate(meas):
        value, err = jk(d, lambda g: fit(g)[0])
        ax.errorbar(
            value * 10,
            4 - j,
            xerr=10 * np.hypot(err, 0.025 if j < 4 else 0.05),
            fmt="o",
            color=SEA if j == 1 else INK,
            capsize=4,
            lw=2,
        )
    for k, col, y in [(1738, RUST, 4.67), (1948, BLUE, 4.16)]:
        ax.axvline(10000 / k, ls=":" if k == 1738 else "-.", lw=1.9, color=col)
        ax.text(10000 / k - 0.09, y, f"{k:,} yr", ha="right", color=col, size=9.5)
    ax.set(
        yticks=range(5),
        yticklabels=labs[::-1],
        xlim=(2.3, 6.1),
        ylim=(-0.54, 5.12),
        xlabel="Expansion per 100 years at today’s rate (%)",
    )
    fig.text(
        0.064,
        0.052,
        "C    Grey crosses failed a match. The lines show constant-speed examples.   D    ¹ Faster half selected early, tested in 2013–25.",
        color=MUTED,
        size=10,
    )
    fig.text(
        0.064,
        0.026,
        "² Narrow oxygen filter on WFPC2 and WFC3. Bars include spatial scatter and an instrumental allowance. A slowing shell could be younger.",
        color=MUTED,
        size=10,
    )
    fig.savefig("shell.png", dpi=180, facecolor="white")


if __name__ == "__main__":
    main()
