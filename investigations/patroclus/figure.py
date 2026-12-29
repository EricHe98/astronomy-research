"""Recompute all four panels from the measured cutouts and position ledgers."""

from verify import (
    ROOT,
    L,
    LOW,
    EQUAL,
    inputs,
    hubble,
    earth,
    restore,
    delete,
    groups,
)
from stats617 import tangent, vanish
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from astropy.time import Time

ink, steel, teal, rust, gold = "#152941", "#48637a", "#007c7c", "#b34321", "#f7bd67"


def label(ax, text):
    ax.set_title(text, loc="left", fontsize=13, pad=12, color=ink, fontweight=700)


def models(ax, r):
    x = np.array([-r, r])
    for b, c, style, label in [
        (LOW, rust, "--", "22.0% mass"),
        (EQUAL, teal, "-", "43.8% mass"),
    ]:
        ax.plot(x, x * (L - b), style, color=c, lw=2.1, label=label, zorder=2)
    ax.axvline(0, lw=0.7, color=steel, zorder=0, alpha=0.35)
    ax.set_xlim(*x)
    ax.grid(axis="y", lw=0.5, alpha=0.26)


def view(ax, p):
    label(ax, "A   Hubble separates the two lights")
    ax.set_axis_off()
    vmax = max(p["a"][[80, 88]].max(axis=(1, 2)))
    for j, i in enumerate([80, 88]):
        img = ax.inset_axes([0.506 * j, 0.28, 0.494, 0.70])
        f = p["a"][i]
        cd = p["cd"][i]
        h = hubble.fit(f, centres=True)
        if (cd @ (h[1] - h[0])) @ p["expected"][i] < 0:
            h = h[::-1]
        # Preserve original pixel polygons, point east to the left in both stamps.
        y, x = np.mgrid[-9.5:10, -9.5:10]
        xy = np.stack([x, y], axis=2) - h.mean(axis=0)
        e, n = (xy @ cd.T).transpose(2, 0, 1)
        img.pcolormesh(
            e,
            n,
            np.maximum(f - np.median(f), 0),
            norm=PowerNorm(0.43, 0, vmax),
            cmap="magma",
            rasterized=True,
        )
        img.set(xlim=(223, -223), ylim=(-181, 181), xticks=[], yticks=[])
        img.set_aspect("equal")
        for sp in img.spines.values():
            sp.set_visible(False)
        img.text(
            0.055,
            0.90,
            Time(float(hubble.roster()[i]["start"]), format="mjd").iso[:10],
            transform=img.transAxes,
            color="white",
            size=9,
            weight=700,
        )
        for name, w in zip(("P", "M"), h - h.mean(axis=0)):
            img.text(
                (cd @ w)[0],
                79,
                name,
                color="white",
                weight="bold",
                ha="center",
                fontsize=11,
            )
        if j == 0:
            img.plot([193, 93], [-144, -144], c="white", lw=1.6)
            img.text(143, -126, "100 mas", ha="center", c="white", size=8.5)
        else:
            img.text(185, -145, "N ↑    E ←", color="white", size=9.5)
    ax.text(
        0,
        0.175,
        "P   Patroclus      M   Menoetius",
        weight=700,
        color=ink,
        fontsize=11.5,
    )
    ax.text(
        0,
        0.045,
        "M supplies 44% of the visible light across four visits.\nNative Hubble pixels, same scale and intensity stretch.",
        va="top",
        fontsize=10,
        color=steel,
    )


def sat(ax, z):
    a = z[(z.n >= 3) & (abs(z.x) <= 80)]
    x, y = vanish(tangent(a), a[["x", "res"]].values).T
    models(ax, 99)
    ax.errorbar(
        x,
        y,
        yerr=a.mad,
        fmt="o",
        ms=5.6,
        c=ink,
        markeredgecolor="white",
        markeredgewidth=0.6,
        ecolor="#8198ab",
        elinewidth=1.0,
        zorder=4,
    )
    ax.set(
        xlabel="Signed separation along scan (mas)",
        ylabel="Offset along scan (mas)",
        ylim=(-24, 24),
    )
    ax.legend(loc="upper left", frameon=False, fontsize=9.7)
    label(ax, "B   Gaia sees very little wobble")
    ax.text(
        0.975,
        0.05,
        "26 visits  ·  bars show CCD scatter",
        color=steel,
        transform=ax.transAxes,
        ha="right",
        fontsize=9,
    )


def ground(ax, a):
    ax.set_title(
        "C   Ground telescopes test the same slopes",
        loc="left",
        pad=24,
        color=ink,
        fontsize=13,
        fontweight=700,
    )
    models(ax, 365)
    # East coordinate shown alone. The decision uses both and no binning.
    data = np.concatenate(
        [
            np.c_[
                x[:, 0],
                y[:, 0],
                np.full(len(g), sc**-2),
                np.full(len(g), np.floor((g.jd.mean() - 2457300) / 365.25)),
            ]
            for g, sc, x, y in earth.coordinates(a)
        ]
    )
    xx, yy, w, season = data.T
    ax.scatter(xx, yy, marker=".", s=7, alpha=0.19, c=steel, lw=0)
    bounds = np.r_[-np.inf, np.arange(-200, 201, 50), np.inf]
    for l, h in zip(bounds[:-1], bounds[1:]):
        m = (xx >= l) & (xx < h)
        xm, ym = np.average(data[m, :2], weights=w[m], axis=0)
        jk = np.array(
            [
                np.average(yy[mask], weights=w[mask])
                for s in np.unique(season)
                if np.any(mask := m & (season != s))
            ]
        )
        err = max(1 / np.sqrt(w[m].sum()), np.std(jk) * np.sqrt(len(jk) - 1))
        ax.errorbar(xm, ym, yerr=err, fmt="o", c=ink, ms=5.6, capsize=3, zorder=4)
    cut = abs(yy) > 109
    for top in [True, False]:
        k = cut & ((yy > 0) == top)
        ax.scatter(
            xx[k],
            np.full(k.sum(), 108 if top else -108),
            marker="^" if top else "v",
            s=11,
            c=steel,
            alpha=0.60,
        )
    ax.set(
        ylim=(-119, 119),
        xlabel="Signed east separation (mas)",
        ylabel="East offset (mas)",
    )
    ax.text(
        0.02,
        1.009,
        f"993 site-nights  ·  {cut.sum()} beyond ±109 mas",
        transform=ax.transAxes,
        color=ink,
        size=9,
        bbox=dict(color="white", alpha=0.92, pad=2, lw=0),
    )
    print(
        "Binned plot east range", xx.min(), xx.max(), "offset range", yy.min(), yy.max()
    )


def forest(ax, a, z):
    label(ax, "D   How much mass belongs to Menoetius?")
    u = z[(z.n >= 3) & (abs(z.x) <= 80)]
    vals = []
    for lab, w in [
        ("Gaia · light centre", np.inf),
        ("Gaia · 55 mas peak", 55.0),
        ("Gaia · 45 mas peak", 45.0),
    ]:
        r = delete(u, groups(u.jd.values), w=w)
        vals.append((lab, r[0], max(r[1], r[8])))
    sets = [
        ("All ground", a),
        ("After 2021", earth.restrict(a, a.jd >= 2459580.5)),
        (
            "Without ATLAS",
            earth.restrict(a, ~a.stn.isin(["T05", "T08", "M22", "R17", "W68"])),
        ),
    ]
    for lab, b in sets:
        s = earth.rmsfits(b)
        vals.append((lab, L - s[0], max([0.021, *s[[1, 3, 6, 9]]])))
    s = earth.pairs(a)
    vals.append(("Night pairs", L - s[0], max(s[[1, 3, 6, 9]])))
    for x, c, ls, title in [(LOW, rust, "--", "22.0%"), (EQUAL, teal, "-", "43.8%")]:
        ax.axvline(x * 100, color=c, lw=1.7, ls=ls, zorder=0)
        ax.text(
            x * 100,
            7.05,
            title,
            ha="center",
            color=c,
            weight="bold",
            bbox=dict(facecolor="white", pad=1, lw=0),
        )
    for i, (name, y, e) in enumerate(vals):
        c = ink if i < 3 else "#156e91"
        ax.errorbar(
            y * 100,
            6 - i,
            xerr=e * 100,
            color=c,
            fmt="o" if i < 3 else "s",
            ms=6,
            capsize=4,
            lw=1.7,
        )
        ax.text(18.8, 6 - i, name, ha="right", va="center", size=9.5, color=c)
    ax.axhline(3.5, color=steel, alpha=0.35, lw=0.6)
    ax.set(
        xlim=(0, 53),
        ylim=(-0.75, 7.65),
        yticks=[],
        xticks=[20, 25, 30, 35, 40, 45, 50],
        xlabel="Mass share (%) at 44.4% of the light",
    )
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(18, 52)


def draw():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelsize": 10.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#afbfca",
            "axes.labelcolor": ink,
            "xtick.color": steel,
            "ytick.color": steel,
        }
    )
    f, axes = plt.subplots(2, 2, figsize=(12.6, 9.6))
    f.subplots_adjust(
        left=0.085, right=0.971, bottom=0.133, top=0.854, wspace=0.245, hspace=0.47
    )
    f.text(
        0.069,
        0.942,
        "Two asteroids nearly balance where their light meets",
        size=22,
        weight="bold",
        color=ink,
    )
    f.text(
        0.07,
        0.897,
        "(617) Patroclus and Menoetius   /   A 22% companion would pull the balance point far from the centre of light.",
        size=12,
        color=steel,
    )
    p = np.load(ROOT / "evidence.npz")
    z, _, _ = inputs(p)
    a = earth.nights(restore(ROOT / "positions.csv.gz"))
    view(axes[0, 0], p)
    sat(axes[0, 1], z)
    ground(axes[1, 0], a)
    forest(axes[1, 1], a, z)
    f.text(
        0.07,
        0.049,
        "B–C   Smooth motion removed from both axes. Triangles mark off-scale nights. Dark ground points show means with grouped errors.",
        color=steel,
        size=9.7,
    )
    f.text(
        0.07,
        0.023,
        "D   Bars show positional errors only. A different light split can shift the ground results by another 4–5 percentage points. Rows overlap.",
        color=steel,
        size=9.7,
    )
    f.savefig(ROOT / "balance.png", dpi=185, facecolor="white")
    plt.close(f)


if __name__ == "__main__":
    draw()
