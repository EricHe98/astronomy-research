"""Redraw the physical prediction and the angular test from the compact data."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

from lens import PAPER, geometry, images
from motion import coords, tracks
from physics import positions, summer, scale_budget
from study import ALL, SMOOTH, calibrate, fit, grouped, observations, rival

navy = "#142f46"
teal = "#006e72"
coral = "#c4452b"
ochre = "#cd8213"
slate = "#49647b"
grid = "#dce6e9"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.2,
        "axes.labelcolor": navy,
        "text.color": navy,
        "xtick.color": slate,
        "ytick.color": slate,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#b4c5cb",
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": grid,
        "grid.linewidth": 0.65,
        "legend.frameon": False,
        "legend.fontsize": 9.5,
        "axes.titleweight": "bold",
        "xtick.major.size": 3,
        "ytick.major.size": 3,
    }
)
a, d = observations()
tr = tracks(a, SMOOTH)
test = fit(a, tr)
angle = test["angle"]
error = scale_budget(a, d, tr, calibrate(d), test, grouped(a, tr)[0])
late = np.linalg.norm(positions(np.array([summer(2027)]), SMOOTH, angle)[0])
cost, single, single_shift = rival(a, tr)
fig = plt.figure(figsize=(13.4, 10.6), facecolor="white")
fig.text(
    0.07,
    0.956,
    "Gaia16aye   /   How far did the two stars bend the light?",
    fontsize=22,
    weight="bold",
)
fig.text(
    0.07,
    0.924,
    "Five brightenings gave the orbit of a foreground pair. Gaia’s position measurements test how far the light bent.",
    fontsize=12,
    color=slate,
)


def panel(rect, letter, title, note):
    ax = fig.add_axes(rect)
    x, y, _w, h = rect
    fig.text(x, y + h + 0.046, letter + "   " + title, fontsize=13.2, weight="bold")
    fig.text(x, y + h + 0.021, note, fontsize=10, color=slate)
    return ax


ax = panel(
    [0.072, 0.536, 0.373, 0.29],
    "A",
    "Two stars make five images",
    "Model at JD 2457659. Gaia sees one unresolved spot.",
)
i = np.argmin(abs(a[:, 0] - 7659))
u, r, m = geometry(a[:, 0], coords(a), SMOOTH)
xy, w = images(u, r, SMOOTH[6], True)
pos = xy[i] @ m.T * 3.04
source = u[i] @ m.T * 3.04
stars = np.outer([-SMOOTH[6], 1], r[i] @ m.T * 3.04) / (1 + SMOOTH[6])
center = np.average(pos, axis=0, weights=w[i])
ax.set_aspect("equal", adjustable="datalim")
ax.set_xlim(-5.2, 5.2)
ax.set_ylim(-2.65, 3.75)
ax.plot(*stars.T[::-1], color=navy, lw=1, ls=":", zorder=2)
ax.scatter(
    *stars.T[::-1],
    marker="*",
    s=[220, 160],
    color=ochre,
    edgecolor="white",
    lw=0.6,
    zorder=5,
)
ax.scatter(
    *pos.T[::-1], s=30 + 58 * w[i], color=teal, edgecolor="white", lw=0.9, zorder=3
)
ax.scatter(
    *source[::-1], marker="o", s=55, facecolor="white", edgecolor=navy, lw=1.6, zorder=4
)
ax.annotate(
    "",
    center[::-1],
    source[::-1],
    arrowprops={
        "arrowstyle": "->",
        "lw": 1.8,
        "color": coral,
        "shrinkA": 6,
        "shrinkB": 1,
    },
)
ax.scatter(*center[::-1], marker="x", s=46, lw=1.8, color=coral, zorder=4)
ax.set_xlabel("East offset  (mas)")
ax.set_ylabel("North offset  (mas)")
ax.invert_xaxis()
ax.text(
    0.03,
    0.96,
    "★   Foreground stars",
    color="#955900",
    transform=ax.transAxes,
    va="top",
    fontsize=9.4,
)
ax.text(
    0.03,
    0.88,
    "●   Images of the giant",
    color=teal,
    transform=ax.transAxes,
    va="top",
    fontsize=9.4,
)
ax.text(
    0.97,
    0.96,
    "○   Unlensed giant",
    ha="right",
    transform=ax.transAxes,
    va="top",
    fontsize=9.4,
)
ax.text(
    0.97,
    0.88,
    "×   Center of images",
    ha="right",
    color=coral,
    transform=ax.transAxes,
    va="top",
    fontsize=9.4,
)

ax = panel(
    [0.555, 0.536, 0.413, 0.29],
    "B",
    "The positions match the forecast",
    "Both axes remove ordinary motion and the changing blend.",
)
x = test["z"] * 3.04
y = test["r"]
bounds = (-2.36, 1.65)
ax.plot(bounds, bounds, color=teal, lw=1.8, label="Fixed 3.04 mas prediction")
ax.axhline(0, color=coral, ls="--", lw=1.4, label="Changing blend alone")
ax.errorbar(
    x,
    y,
    yerr=test["e"],
    fmt="o",
    markeredgewidth=0.35,
    markersize=4.8,
    markeredgecolor="white",
    color=navy,
    ecolor="#8ba5bb",
    alpha=0.84,
    lw=0.8,
    label="112 Gaia scans",
)
ax.set(
    xlim=bounds,
    ylim=bounds,
    xlabel="Residualized predicted shift (mas)",
    ylabel="Residualized measured shift (mas)",
)
ax.legend(loc="upper left", borderaxespad=0.55, handlelength=1.75)
j = np.argmin(x)
ax.annotate(
    f"{(test['z'][j] / test['e'][j])**2 / test['info']:.0%} of the weight",
    xy=(x[j], y[j]),
    xytext=(-1.30, -2.07),
    fontsize=9.3,
    color=slate,
    arrowprops={"arrowstyle": "->", "color": slate},
)
ax.text(
    0.96,
    0.20,
    "Fitted scale",
    color=teal,
    ha="right",
    fontsize=10,
    transform=ax.transAxes,
)
ax.text(
    0.96,
    0.11,
    f"{angle:.2f} ± {error:.2f} mas",
    color=teal,
    ha="right",
    fontsize=14,
    weight="bold",
    transform=ax.transAxes,
)

ax = panel(
    [0.072, 0.12, 0.373, 0.27],
    "C",
    "One lens fails the light test",
    "Best single lens found from positions, with no dilution.",
)
ratio = 0.22 + 0.78 * tr["A"]
g = d["g"][:, 0]
base = np.linalg.lstsq(ratio[:, None] / g[:, None], np.ones(len(g)), rcond=None)[0][0]
x = a[:, 0]
ax.scatter(
    x,
    ratio,
    facecolors="none",
    edgecolors=teal,
    linewidths=1.45,
    s=84,
    label="Two stars",
)
ax.scatter(x, single, color=coral, marker="x", lw=1.5, s=42, label="One star")
ax.errorbar(
    x,
    g / base,
    yerr=d["g"][:, 1] / base,
    fmt="o",
    color=navy,
    lw=1,
    ms=3.7,
    label="Gaia brightness",
)
ax.set(
    xlim=(7460, 7970),
    ylim=(0.56, 6.27),
    xlabel="Visit date  (JD − 2,450,000)",
    ylabel="G light / usual brightness",
)
ax.annotate(
    f"{g[i] / base:.2f}× seen",
    xy=(x[i], g[i] / base),
    xytext=(7740, 5.2),
    fontsize=10,
    color=navy,
    arrowprops={"arrowstyle": "->", "color": navy},
)
ax.annotate(
    f"{single[i]:.2f}× limit",
    xy=(x[i], single[i]),
    xytext=(7492, 2.55),
    fontsize=10,
    color=coral,
    arrowprops={"arrowstyle": "->", "color": coral},
)
ax.legend(loc="upper left", handlelength=0.95)
ax.xaxis.set_major_locator(MultipleLocator(100))

ax = panel(
    [0.555, 0.12, 0.413, 0.27],
    "D",
    "Where to look in August 2027",
    f"The foreground pair should be about {late:.0f} mas southwest.",
)
dates = np.linspace(summer(2019), summer(2030), 600)
years = 2019.62 + (dates - summer(2019)) / 365.25


def sep(p, theta):
    return np.linalg.norm(positions(dates, p, theta)[0], axis=1)


spread = np.array(
    [
        sep(p, s)
        for p in (PAPER, SMOOTH, ALL)
        for s in (angle - error, angle + error)
    ]
)
ax.fill_between(
    years,
    spread.min(0),
    spread.max(0),
    alpha=0.16,
    color=teal,
    lw=0,
    label="Scale + model range",
)
ax.plot(years, sep(SMOOTH, angle), lw=2.1, color=teal, label="Earth motion included")
ax.scatter([2021.62], [50], marker="D", s=42, color=coral, zorder=4)
ax.text(2021.62, 54, "~50 mas in 2021", fontsize=9.7, color=coral, ha="center")
ax.text(2021.62, 59, "Earlier estimate", fontsize=9.7, color=coral, ha="center")
for year in (2021, 2027):
    p = np.linalg.norm(positions(np.array([summer(year)]), SMOOTH, angle)[0])
    ax.plot(year + 0.62, p, "o", color=teal, ms=6)
    ax.text(year + 0.62, p - 11, f"{p:.0f} mas", ha="center", weight="bold", color=teal)
ax.set(
    xlim=(2018.85, 2030.9),
    ylim=(0, 82),
    xlabel="Calendar year",
    ylabel="Predicted separation  (mas)",
)
ax.legend(loc="lower right", handlelength=1.5)
ax.xaxis.set_major_locator(MultipleLocator(2))
fig.text(
    0.07,
    0.036,
    "One mas is a thousandth of an arcsecond. Bars show working visit errors before projection. The shaded range is a sensitivity test.",
    fontsize=10,
    color=slate,
)
fig.text(
    0.07,
    0.015,
    "Gaia DR4  ·  2014–2020     /     Light-curve orbit from Wyrzykowski et al. (2020)     /     Foreground barycenter relative to the unlensed giant in D",
    fontsize=9,
    color=slate,
)
fig.savefig("lensing.png", dpi=185)
