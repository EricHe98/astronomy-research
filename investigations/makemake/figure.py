"""Rebuild the evidence figure from the same archive derivatives as verify.py."""

import os
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.ndimage import map_coordinates
from astropy.time import Time
from forecast import sample
from orbit import geometry, search, prediction, refine, orbit
from encounters import curves, calendar, draws, event
from detect import scan, library, R
from webb import maps, response

ink = "#14273b"
blue = "#176bab"
teal = "#087769"
red = "#b84925"
grey = "#536476"


def title(ax, t):
    ax.set_title(t, loc="left", pad=10, fontsize=13, weight="bold", color=ink)


def charts():
    os.chdir(Path(__file__).resolve().parent)
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "axes.labelcolor": ink,
            "text.color": ink,
            "xtick.color": grey,
            "ytick.color": grey,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#95a6b4",
            "axes.axisbelow": True,
        }
    )
    fig = plt.figure(figsize=(12, 9.7), facecolor="white")
    gs = fig.add_gridspec(
        2,
        2,
        left=0.077,
        right=0.975,
        bottom=0.099,
        top=0.87,
        hspace=0.43,
        wspace=0.22,
        height_ratios=(1, 0.96),
    )
    ax, b, c, d = [fig.add_subplot(q) for q in gs]
    fig.text(
        0.076,
        0.947,
        "When could a moon cast a shadow on Makemake?",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.077,
        0.909,
        "Two telescopes trace the orbit. An eight-hour observing run may have caught a shadow in 2015.",
        fontsize=13,
        color=grey,
    )
    data = dict(np.load("hst.npz"))
    k, g, xy = sample(data)
    early = search(g[:9], xy[:9])[:2]
    v, cost, C = refine(early[0][0], g, xy)
    j = k.index("ifmc02")
    title(ax, "A    Hubble resolves the two predictions")
    # Resample north up, east left. Show the same residual and
    # candidate masks used to find the peak, in sky coordinates.
    m = data[k[j] + "_w"]
    layer = scan(data[k[j]], library(data, k[j]), data[k[j] + "_exp"])[1][0]
    ext = [485, -375, -635, -90]
    E, N = np.meshgrid(np.linspace(*ext[:2], 430), np.linspace(*ext[2:], 273))
    U, V = np.linalg.solve(m, [E.ravel(), N.ravel()])
    im = map_coordinates(layer, [R + V, R + U], order=1).reshape(E.shape)
    ax.imshow(im, origin="lower", extent=ext, cmap="magma", vmin=-3.0, vmax=12)
    ax.set(xlabel="East offset (mas)   ←", ylabel="North offset (mas)")
    ax.text(
        0.03,
        0.925,
        "7 Jan 2026   /   compact-source score",
        transform=ax.transAxes,
        color="white",
        size=10,
        bbox=dict(fc="#25183c", ec="none", alpha=0.78, pad=2),
    )
    for (u, _, cv), color, name, tx, ty in zip(
        early, ["#91fff0", "#ffd799"], ["A", "Mirror B"], [185, -196], [-390, -275]
    ):
        p = prediction(u, g[j : j + 1])[0]
        ax.add_patch(Circle(p, 39, fill=False, edgecolor=color, lw=1.6))
        ax.annotate(
            name,
            p,
            (tx, ty),
            color=color,
            weight="bold",
            arrowprops=dict(arrowstyle="-", color=color, shrinkB=17),
        )
    ax.text(
        0.03,
        0.05,
        "Forecast miss     "
        + "   /   ".join(
            f"{s}  {np.linalg.norm(prediction(u,g[j:j+1])[0]-xy[j]):.0f} mas"
            for s, (u, _, _) in zip(["A", "B"], early)
        ),
        transform=ax.transAxes,
        color="white",
    )
    title(b, "B    Webb sees a contrast peak to the north")
    key = "jw01254-o004-G395M"
    with np.load("webb.npz") as f:
        block = f[key]
    loc = [prediction(u, geometry()[key][None])[0] for u, _, _ in early]
    for p, color, name in zip(loc, [teal, red], ["A", "Mirror B"]):
        pa = np.degrees(np.arctan2(*p))
        angles = (pa + np.arange(180) * 2 + 180) % 360 - 180
        a = response(block, p) * 100
        ix = angles.argsort()
        b.plot(
            angles[ix],
            a[ix],
            lw=1.7,
            color=color,
            label=f"{name} radius  {np.linalg.norm(p):.0f} mas",
        )
        b.scatter(pa, a[0], color=color, s=63, zorder=5, edgecolor="white")
    b.axhline(0, color=grey, alpha=0.35)
    b.set(
        xticks=np.arange(-180, 181, 60),
        xlim=(-180, 180),
        ylim=(-1.9, 2.35),
        xlabel="Sky angle from north toward east (degrees)",
        ylabel="Opposite-side difference (% of peak)",
    )
    b.text(
        0.02,
        0.94,
        "2023   /   3.18–3.58 µm minus continuum",
        transform=b.transAxes,
        color=grey,
        va="top",
        fontsize=10,
    )
    b.annotate(
        "Forecasts",
        xy=(16, 1.37),
        xytext=(59, 1.53),
        arrowprops=dict(arrowstyle="-", color=grey),
        fontsize=10,
    )
    b.legend(frameon=False, loc="lower center", ncol=2, fontsize=9)
    title(c, "C    The best years to look were around 2013")
    grid = curves()
    pars, z = draws(v, C, grid, n=256)
    w = calendar(np.vstack([v, pars]), grid)
    yr = Time(w[0, :, 1], format="mjd").decimalyear
    for a in (c, d):
        a.axhspan(0, 800, color="#ecf3e7")
        a.axhline(800, color="#588040", ls=":", lw=1.4)

    def band(a, t, x, color, name, lw):
        lo, hi = np.percentile(x[1:], [2.5, 97.5], axis=0)
        a.fill_between(t, lo, hi, color=color, alpha=0.135, lw=0)
        a.plot(t, x[0], color=color, lw=lw, label=name)

    for j, color, lab in [(2, blue, "Earth view"), (4, red, "Sun view")]:
        band(c, yr, w[:, :, j], color, lab, 1.55)
    c.set(
        xlim=(2008.3, 2018.8),
        xticks=range(2009, 2019, 2),
        ylim=(0, 2480),
        xlabel="Year of light arrival at Earth",
        ylabel="Closest projected spacing (km)",
    )
    ev = event(v, grid)
    yr0 = Time(ev[2], format="mjd").decimalyear
    c.scatter([yr0], [ev[3]], color=red, s=42, edgecolor="white", zorder=5)
    c.text(
        2008.6,
        130,
        "Possible overlap below 800 km",
        size=9.5,
        color="#345a2a",
        bbox=dict(fc="white", alpha=0.9, ec="none", pad=2),
    )
    c.annotate(
        "Feb 2015",
        xy=(yr0, ev[3]),
        xytext=(2012.5, 1570),
        arrowprops=dict(arrowstyle="->", color=grey),
        fontsize=10,
    )
    c.legend(loc="upper center", frameon=False, ncol=2, fontsize=10)
    title(d, "D    A shadow is possible. A miss still fits.")
    hr = np.linspace(17, 29, 121)
    t = np.interp(57079.0 + hr / 24, grid(grid.x)[:, 0], grid.x)
    pos = np.array([orbit(p, t) for p in np.vstack([v, pars])])
    d.axvspan(18.8, 26.8, color="#64758a", alpha=0.075)
    for start, color, lab in [(1, blue, "Moon in front"), (4, red, "Moon’s shadow")]:
        impact = np.linalg.norm(
            np.cross(pos, grid(t)[None, :, start : start + 3]), axis=-1
        )
        band(d, hr, impact, color, lab, 2)
    d.annotate(
        "",
        xy=(18.8, 2070),
        xytext=(26.8, 2070),
        arrowprops=dict(arrowstyle="<->", color=ink, lw=1.25),
    )
    d.text(22.8, 2130, "Approx. observing span", ha="center", size=10)
    d.set(
        xlim=(17, 29),
        xticks=range(18, 29, 2),
        xticklabels=["18", "20", "22", "00", "02", "04"],
        xlabel="26–27 February 2015 (UTC)",
        ylim=(0, 2400),
        ylabel="Projected spacing (km)",
    )
    d.legend(loc="lower center", ncol=2, frameon=False, fontsize=9.4)
    fig.text(
        0.076,
        0.015,
        "Shading shows 95% model ranges for a fixed circular orbit. The 800 km threshold assumes radii of 715 and 85 km. No dip has been measured.",
        size=10,
        color=grey,
    )
    fig.savefig("shadows.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    charts()
