"""Redraw on the same angular and contrast scales from the compact maps."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Circle

from positions import H25, W25
from stis import CS, PIX, score, search
from verify import model, motion, read, sites


def scatter(z):
    x, y = sites(CS - W25, np.zeros(2), 30).T
    u, v = np.mgrid[-159:157:11, -165:65:17]
    use = u**2 + v**2 >= 23**2
    rolls = np.clip(z[:8], -4, 4).reshape(4, 2, *z.shape[1:]).sum(0) / 2
    tab = rolls[:, 175 + y[:, None] + u[use], 185 + x[:, None] + v[use]]
    tab = tab[:, :, np.isfinite(tab).all((0, 1))]
    idx = np.arange(tab.shape[2])
    return tab[:, tab.min(0).argmax(0), idx], tab[:, tab.sum(0).argmax(0), idx], rolls


def image(ax, img, origin, step):
    _y, _x = np.indices(img.shape)
    e = origin[0] + step * np.arange(img.shape[1])
    n = origin[1] + step * np.arange(img.shape[0])
    h = step / 2
    pic = ax.imshow(
        img,
        extent=(e[0] - h, e[-1] + h, n[0] - h, n[-1] + h),
        origin="lower",
        vmin=-3,
        vmax=6,
        cmap="magma",
        interpolation="nearest",
    )
    ax.set_xlim(-9130, -10090)
    ax.set_ylim(8030, 8990)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.add_patch(Circle(CS, 74, facecolor="none", edgecolor="white", lw=1.35, ls="--"))
    ax.add_patch(Circle(W25, 80, facecolor="none", edgecolor="#63ffff", lw=1.65))
    ax.plot([-9210, -9410], [8110, 8110], color="white", lw=2.4)
    ax.text(-9310, 8135, "0.2″", color="white", ha="center", fontsize=9)
    return pic


def draw():
    d, _b = read()
    sol = motion(d)
    controls, summits, rolls = scatter(d["web"])
    ink = "#172d42"
    teal = "#00786a"
    orange = "#b45121"
    slate = "#50627a"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.edgecolor": ink,
            "axes.titleweight": "bold",
            "xtick.color": slate,
            "ytick.color": slate,
        }
    )
    f = plt.figure(figsize=(14, 9), facecolor="#fcfcfb")
    f.text(
        0.052,
        0.951,
        "Fomalhaut cs2  /  A suggestive spot, uncertain motion",
        fontsize=23,
        weight="bold",
    )
    f.text(
        0.053,
        0.914,
        "Both Webb views peak at the prediction when combined. Neither half of the exposures gives a standout signal.",
        fontsize=13,
        color=slate,
    )
    top = f.add_gridspec(
        1, 4, left=0.054, right=0.949, top=0.851, bottom=0.512, wspace=0.085
    )
    names = [
        "A   Hubble  ·  Sep 2023",
        "B   Webb  ·  Jul 2025",
        "C   Webb  ·  Jul 2025",
        "D   Hubble  ·  Aug 2025",
    ]
    subs = [
        "18 visits  /  discovery",
        "Roll 1  /  four filters",
        "Roll 2  /  four filters",
        "6 visits  /  11 of 654 as high",
    ]
    for i in range(4):
        a = f.add_subplot(top[0, i])
        a.set_title(names[i], loc="left", pad=8, fontsize=11)
        if i in (0, 3):
            pic = image(
                a, score(d["discovery" if i == 0 else "test"]), [-326 * PIX] * 2, PIX
            )
        else:
            image(a, rolls[i - 1], W25 - np.array([185, 175]) * 30, 30)
        a.text(0, -0.065, subs[i], transform=a.transAxes, fontsize=10, color=slate)
    f.text(
        0.055,
        0.462,
        "Dashed white circle   2023 position       Cyan circle   July 2025 forecast       North ↑   East ←",
        fontsize=10,
    )
    bar = f.colorbar(
        pic,
        cax=f.add_axes([0.750, 0.458, 0.194, 0.009]),
        orientation="horizontal",
        ticks=[-3, 0, 3, 6],
        extend="both",
    )
    bar.ax.tick_params(labelsize=8, pad=1)
    bar.ax.set_title("Local contrast score", fontsize=9, pad=4)
    bl = f.add_axes([0.09, 0.119, 0.399, 0.264])
    br = f.add_axes([0.588, 0.119, 0.352, 0.264])
    for ax in [bl, br]:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(True, color="#dfe5e9", lw=0.7)
        ax.set_axisbelow(True)
    bl.set_title(
        "E   If the two spots are the same object", loc="left", pad=11, fontsize=13
    )
    t = np.linspace(0, (60895 - 60206) / 365.25, 101)
    u = t * 365.25 / 357.7
    pred = 110 * u
    err = np.hypot((1 - u) * 21, u * 22)
    bl.fill_between(t, pred - err, pred + err, color=teal, alpha=0.095)
    bl.plot(t, pred, color=teal, lw=2, label="Published motion")
    bl.plot(
        t,
        [model(i, CS)["belt"][1] - CS[1] for i in t],
        color=orange,
        lw=1.8,
        ls="--",
        label="Circular belt",
    )
    bl.axhline(0, lw=1.3, ls=":", color=ink, label="Fixed to star")
    for epoch, val, sym, col, er, fill in [
        (60206, sol["old"][1], "o", ink, 25, True),
        (60563.7, 8525, "s", slate, 22, False),
        (60869, sol["new"][1], "D", teal, 30, False),
        (60894.6, search(d["test"], H25)["peak"][1], "o", ink, 42, False),
    ]:
        bl.errorbar(
            (epoch - 60206) / 365.25,
            val - CS[1],
            er,
            fmt=sym,
            ms=7,
            capsize=3,
            color=col,
            markerfacecolor=col if fill else "white",
            zorder=5,
        )
    bl.set_xticks([0, 0.98, 1.85], ["Sep 2023", "Sep 2024", "Jul–Aug 2025"])
    bl.set(xlim=(-0.1, 2.04), ylim=(-43, 282), ylabel="North of 2023 reference (mas)")
    bl.legend(loc="upper left", fontsize=9, frameon=False)
    br.set_title(
        "F   Does the signal survive a split?", loc="left", pad=11, fontsize=13
    )
    br.scatter(
        *controls,
        s=18,
        c="#8da2b2",
        alpha=0.85,
        linewidths=0,
        label="167 comparison regions",
    )
    i = np.argmax(summits.sum(0))
    br.scatter(
        *summits[:, i], marker="X", c=orange, s=78, label="Strongest sum elsewhere"
    )
    br.scatter(
        *rolls[:, 175, 185],
        marker="*",
        s=195,
        c=teal,
        edgecolor="white",
        lw=0.55,
        label="All five offsets",
        zorder=5,
    )
    for q, mark, label in zip(
        d["disjoint"],
        ["s", "^", "v"],
        ["No opposite view", "Odd offsets", "Even offsets"],
        strict=True,
    ):
        br.scatter(
            *q[:, 175, 185],
            marker=mark,
            c="#7b3387",
            edgecolor="white",
            lw=0.75,
            s=72,
            label=label,
            zorder=5,
        )
    threshold = rolls[:, 175, 185].min()
    br.axhline(threshold, lw=1, color=teal, ls=":")
    br.axvline(threshold, lw=1, color=teal, ls=":")
    br.set(
        xlim=(-1, 8.5),
        ylim=(-1, 6),
        xlabel="Webb roll 1 score",
        ylabel="Webb roll 2 score",
    )
    br.legend(
        fontsize=8.0,
        loc="upper left",
        frameon=False,
        ncol=2,
        handletextpad=0.3,
        columnspacing=0.8,
    )
    f.text(
        0.053,
        0.035,
        "Open points are tentative. Shading propagates position errors. In F, grey dots use all offsets. Purple symbols show alternative reductions.",
        color=slate,
        fontsize=9.7,
    )
    f.savefig("cloud.png", dpi=175)
    plt.close(f)


if __name__ == "__main__":
    draw()
