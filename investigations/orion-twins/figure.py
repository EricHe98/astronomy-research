"""Recreate the deciding figure using only the compact evidence."""

from verify import FILE, ROOT, SECTORS, table_data, table
from geometry import GAP, orbit, prediction, shape
import numpy as np
from early import early
from campaign import sector
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

ink = "#152f46"
green = "#007973"
red = "#b44125"
grey = "#536a80"
plum = "#793d87"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.titlecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#95a5b4",
        "axes.titleweight": "bold",
        "ytick.color": grey,
        "xtick.color": grey,
        "font.family": "DejaVu Sans",
        "axes.titlesize": 14,
    }
)


def axis(a, title):
    a.set_title(title, loc="left", pad=12)
    a.set_axisbelow(True)
    a.grid(axis="y", color="#d9e4eb", lw=0.75)


def frozen(a, dev, gaps):
    axis(a, "A    Time from eclipse A to eclipse B")
    t, y, err = np.array(gaps).T
    x = np.linspace(0, t[-1], 500)

    # Local covariance including the common intercept.
    def jac(x):
        return np.column_stack(
            [
                np.ones(len(x)),
                (prediction(x, dev[2] + 0.0001) - prediction(x, dev[2] - 0.0001))
                / 0.0002,
            ]
        )

    H = jac(t[:3]) / err[:3, None]
    u = np.sqrt(np.sum((jac(x) @ np.linalg.inv(H.T @ H)) * jac(x), axis=1))
    g = GAP * 24
    f = g + dev[1] + prediction(x, dev[2])
    a.axvspan(18.2, 23, color="#f1e9f7", alpha=0.78)
    a.fill_between(x, f - u, f + u, color=green, alpha=0.13)
    a.plot(x, f, color=green, lw=2.4, label="Turning orbit")
    a.axhline(g + dev[0], color=red, lw=2, ls="--", label="Constant gap")
    a.fill_between(
        x,
        g + dev[0] - (err[:3] ** -2).sum() ** -0.5,
        g + dev[0] + (err[:3] ** -2).sum() ** -0.5,
        color=red,
        alpha=0.08,
    )
    for i, lab in enumerate(["Ground", "S6", "S32", "S98", "S110"]):
        a.errorbar(
            t[i],
            y[i] + g,
            err[i],
            fmt="o" if i < 3 else "D",
            color=ink if i < 3 else plum,
            ms=7,
            mec="white",
            capsize=4,
            lw=1.7,
            zorder=4,
        )
        a.annotate(
            lab,
            (t[i], y[i] + g),
            xytext=[(9, 14), (-33, -8), (-1, 36), (-34, 7), (7, 1)][i],
            textcoords="offset points",
            size=10,
            color=plum if i > 2 else ink,
            fontweight="bold",
        )
    a.set(
        xticks=[0, 5, 10, 15, 20],
        xlim=(-0.85, 24.6),
        ylim=(77.28, 82.75),
        ylabel="Hours between the two eclipse centers",
        xlabel="Years from the original reference epoch (January 2005)",
    )
    a.text(20.6, 82.38, "Withheld", ha="center", color=plum, weight="bold", size=10)
    a.legend(
        frameon=False,
        loc="upper left",
        title="Forecasts from the first three points",
        alignment="left",
    )
    a.text(
        0.98,
        0.04,
        "Shading shows forecast uncertainty",
        ha="right",
        transform=a.transAxes,
        color=grey,
        fontsize=9,
    )


def location(a, v):
    a.set_title("B    Where the light vanished", loc="left", pad=12)
    img = v["image"].mean(0)
    lim = np.max(abs(img.reshape(15, 15)[5:10, 5:10]))
    xy = v["xy"]
    a.imshow(
        img.reshape(15, 15),
        cmap="RdBu_r",
        vmin=-lim,
        vmax=lim,
        origin="lower",
        extent=[-7.5, 7.5, -7.5, 7.5],
    )
    a.set(xlim=(-4.4, 4.4), ylim=(-4.4, 4.4), xticks=[], yticks=[])
    a.scatter(
        *(v["pos"] - 7).T,
        edgecolor=ink,
        facecolor="none",
        s=57,
        lw=1.1,
        label="Gaia neighbors",
    )
    a.add_patch(Circle(xy - 7, 0.58, edgecolor="white", fill=False, lw=2))
    a.annotate(
        "Brown dwarfs",
        xy - 7,
        xytext=(-3.85, 3.64),
        arrowprops=dict(arrowstyle="->", color=ink, lw=1.3, shrinkB=18),
        weight="bold",
        size=10,
    )
    a.text(
        -4.05,
        -4.0,
        "Red = dimming   •   circles = neighbors",
        size=9,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=2),
    )
    a.set_xlabel("Sector 98 difference image  ·  21″ per pixel")
    for spine in a.spines.values():
        spine.set_visible(False)


def profiles(a, j, rows, dev):
    axis(a, ["C    A arrived earlier", "D    B arrived later"][j])
    edges = np.arange(-8.5, 9, 1)
    bins = (edges[1:] + edges[:-1]) / 2
    x = np.linspace(-8, 8, 601)
    sectors = []
    model = [[], []]
    for s, t, y, ev, year in rows:
        common = ev.groupby("j").oc.mean().mean()
        curves = []
        for r in ev[ev.j == j].itertuples():
            h = (t - r.c) * 24
            ok = abs(h) < 12
            H = np.vander(h[ok], 2)
            dt = np.median(np.diff(t)) * 24
            b = shape((h[ok] - r.oc) / 0.945, j, 220, dt / 0.945)
            trend = H @ np.linalg.lstsq(H, y[ok] + r.depth * b, rcond=None)[0]
            u = h[ok] - common
            f = (y[ok] - trend) / r.depth
            curves.append([np.mean(f[(u >= l) & (u < l + 1)]) for l in edges[:-1]])
        sectors.extend(curves)
        for m, g in enumerate([dev[1] + prediction(year, dev[2]), dev[0]]):
            model[m].append(-shape((x - (j - 0.5) * g) / 0.945, j, 220, dt / 0.945))
    a.axhline(0, color=grey, lw=0.7)
    for m, lab in enumerate(["Turning orbit", "Constant gap"]):
        a.plot(
            x,
            np.mean(model[m], 0),
            ls="--" if m else "-",
            color=red if m else green,
            lw=2,
            label=lab,
        )
    ys = np.array(sectors)
    a.errorbar(
        bins,
        np.mean(ys, axis=0),
        np.std(ys, axis=0, ddof=1) / np.sqrt(len(ys)),
        fmt="o",
        capsize=2,
        ms=5,
        lw=1.1,
        color=plum,
        mec="white",
        label=f"{len(ys)} withheld eclipses",
    )
    a.set(
        xlim=(-8.6, 8.6),
        ylim=(-1.41, 0.68),
        xticks=np.arange(-8, 9, 2),
        xlabel="Hours from reference center, common shift removed",
    )
    a.set_ylabel("Light change / fitted eclipse depth")
    a.legend(loc="lower " + ("right" if j == 0 else "left"), frameon=False, fontsize=9)
    a.text(
        0.03,
        0.91,
        "One-hour bins   •   error bars across eclipses",
        color=grey,
        transform=a.transAxes,
        size=10,
    )


def main():
    data = np.load(FILE)
    z = early(table(data, "old"))[0]
    gaps = [[0, z[1] - z[0], 0.10]]
    late = []
    for s in SECTORS:
        v = table_data(data, s)
        t, y = v["t"], v["y"]
        events, b = sector(s, t, y, [v["static"], v["moving"]])
        gaps.append(b["row"])
        if s > 32:
            late.append((s, t, y[:, 0], events[events.phot == 0], b["row"][0]))
    dev = orbit(gaps[:3])
    fig = plt.figure(figsize=(13, 9.2), facecolor="white")
    fig.text(
        0.073,
        0.945,
        "V2384 Orionis  ·  The gap between eclipses grew by nearly three hours",
        size=19.4,
        weight="bold",
    )
    fig.text(
        0.073,
        0.904,
        "Young brown dwarfs   /   A turning orbit predicted the wider gap. Starspots could shift the apparent centers.",
        size=12,
        color=grey,
    )
    grid = fig.add_gridspec(
        2,
        1,
        left=0.075,
        bottom=0.10,
        top=0.828,
        right=0.966,
        hspace=0.43,
        height_ratios=[1.08, 1],
    )
    top = grid[0].subgridspec(1, 2, width_ratios=[1.85, 1], wspace=0.16)
    bot = grid[1].subgridspec(1, 2, wspace=0.215)
    frozen(fig.add_subplot(top[0]), dev, gaps)
    location(fig.add_subplot(top[1]), table_data(data, 98))
    for j in (0, 1):
        profiles(fig.add_subplot(bot[j]), j, late, dev)
    fig.text(
        0.073,
        0.013,
        "Published I, J, H and K photometry and NASA TESS   /   Bottom panels use only the reserved sectors 98 and 110.",
        size=10,
        color=grey,
    )
    fig.savefig(ROOT / "eclipses.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
