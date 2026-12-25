"""Draw the evidence figure from committed numbers, no network or caches."""

import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse
from matplotlib.ticker import MultipleLocator

HERE = Path(__file__).resolve().parent
d = json.loads((HERE / "evidence.json").read_text(encoding="utf-8"))
o = d["optical"]
review = d["retrospective"]
height = 14.55
scale = 10.15 / height


def Y(x):
    return 1 - (1 - x) * scale


ink = "#122F45"
muted = "#496275"
teal = "#007977"
gold = "#B95018"
violet = "#735895"
grid = "#DFE7ED"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#9db0bb",
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "legend.fontsize": 9.1,
        "axes.labelsize": 10.8,
        "axes.labelpad": 6,
    }
)
fig = plt.figure(figsize=(14, height), facecolor="white")


def rule(y):
    fig.add_artist(
        Line2D([0.054, 0.961], [Y(y), Y(y)], transform=fig.transFigure, color=grid, lw=1.0)
    )


def text(x, y, t, sz=10, c=ink, weight="normal"):
    fig.text(x, Y(y), t, fontsize=sz, color=c, fontweight=weight, va="center")


def title(x, y, l, t, sub):
    text(x, y, l, 12, teal, "bold")
    text(x + 0.024, y, t, 13, ink, "bold")
    text(x, y - 0.025, sub, 9.6, muted)


def axes(x, y, w, h):
    a = fig.add_axes([x, Y(y), w, h * scale])
    a.grid(axis="y", color=grid, lw=0.7)
    a.set_axisbelow(True)
    return a


text(0.054, 0.961, "J0413+0721    /    Probable warm debris around a white dwarf", 19, ink, "bold")
text(
    0.055,
    0.926,
    "Established infrared excess   ·   Probable Ca II emission on one night   ·   Suggestive evidence for orbiting gas",
    11.6,
    muted,
)
cart = fig.add_axes([0.813, Y(0.915), 0.145, 0.08 * scale])
cart.set(xlim=(-3, 3), ylim=(-1.5, 1.5))
cart.set_axis_off()
for i in np.linspace(1.05, 2.45, 13):
    cart.add_patch(
        Ellipse(
            (0, 0.03),
            2 * i,
            0.63 * i,
            angle=9,
            fill=False,
            edgecolor=teal if i < 1.55 else gold,
            alpha=0.8,
            lw=1.3,
        )
    )
cart.add_patch(Circle((0, 0.03), 0.25, facecolor=ink))
cart.text(0, -1.34, "Possible disk  ·  illustration only", ha="center", fontsize=8.6, color=muted)
rule(0.899)
title(
    0.054,
    0.869,
    "A",
    "Metals absorb starlight",
    "Sloan, 1 November 2024. Calcium absorption is resolved.",
)
for ix, (key, label) in enumerate([("CaK", "Calcium K"), ("Mg4482", "Magnesium II region")]):
    v = o["absorption"][key]
    a = axes(0.096 + ix * 0.201, 0.591, 0.182, 0.207)
    w = np.array(v["w"])
    y = np.array(v["flux"])
    a.axhline(1.0, ls=":", color=muted, lw=1)
    a.axvline(v["center"], ymax=0.81, color=gold, ls="--", lw=1)
    a.errorbar(
        w,
        y,
        v["error"],
        fmt="o-",
        color=ink,
        ms=3.3,
        lw=1.3,
        ecolor="#7793A6",
        elinewidth=1,
        capsize=1.8,
    )
    a.set_ylim(0.27, 1.37)
    a.set_xlim(w.min() - 0.45, w.max() + 0.45)
    a.set_xlabel("Wavelength (Å)")
    a.xaxis.set_major_locator(MultipleLocator([8, 3][ix]))
    a.ticklabel_format(axis="x", style="plain", useOffset=False)
    a.text(
        0.5, 0.94, label, transform=a.transAxes, ha="center", va="top", weight="bold", fontsize=9.7
    )
    if ix:
        a.tick_params(axis="y", labelleft=False)
    else:
        a.set_ylabel("Flux / local continuum")
title(
    0.542,
    0.869,
    "B",
    "Three calcium lines stacked from one night",
    "The open point omits the suspect 8554.6 Å pixel from the +300 km/s bin.",
)
b = axes(0.587, 0.591, 0.369, 0.207)
model = o["profiles"]["main"]
r = model["axis"]
v = np.array(r["v"])
y = np.array(r["y"])
cov = np.array(r["cov"])
mats = []
vx = []
for lo in np.arange(-720, 719, 120):
    # The fourth window tests hydrogen separately. It is never part of the Ca stack.
    mask = (v >= lo) & (v < lo + 120) & (np.array(r["j"]) < 3)
    weight = mask / np.diag(cov)
    weight /= weight.sum()
    mats.append(weight)
    vx.append(v @ weight)
L = np.array(mats)
b.axhline(1.0, ls=":", lw=1.1, color=muted)
b.errorbar(
    vx,
    1 + L @ y,
    np.sqrt(np.diag(L @ cov @ L.T)),
    fmt="o",
    ms=4.4,
    color=ink,
    capsize=2,
    elinewidth=1.2,
    label="Sloan, 1 Nov 2024",
    zorder=4,
)
check = review["spike"]["coadd"]["panel_b"]
for name in ["full", "dropped"]:
    point = check[name]
    if name == "full":
        assert np.isclose(point["flux"], 1 + (L @ y)[8])
    else:
        b.errorbar(
            point["velocity"],
            point["flux"],
            yerr=point["error"],
            fmt="o",
            ms=6.0,
            mec=gold,
            mew=1.4,
            mfc="white",
            color=gold,
            capsize=2,
            elinewidth=1,
            zorder=6,
        )
for k, c, style, label in [
    ("annulus", teal, "-", "Orbiting ring"),
    ("magnetic", gold, "--", "Magnetic calcium"),
    ("paschen", violet, ":", "Hydrogen"),
]:
    b.plot(
        vx,
        1
        + L @ np.array(review["magnetic"]["main"]["pred"] if k == "magnetic" else model["pred"][k]),
        ls=style,
        c=c,
        lw=2,
        label=label,
    )
b.set(xlim=(-740, 740), xlabel="Line-of-sight velocity (km/s)", ylabel="Flux / local continuum")
b.set_ylim(min(0.89, b.get_ylim()[0] - 0.015), b.get_ylim()[1] + 0.17)
b.legend(ncol=2, loc="upper center", columnspacing=1.4, handlelength=2.3, borderpad=0.19)
rule(0.508)
reg = d["require_bright_reference"]["three"]
title(
    0.054,
    0.476,
    "C",
    "A second telescope sees the infrared rise",
    f"Teal rings · 65 registered images give {reg['amp']:.2f} ± {reg['noise']:.2f} × the predicted excess.",
)
a = axes(0.096, 0.168, 0.38, 0.237)
q = d["spherex"]["bins"]
wave = np.array([z["wl"] for z in q])
obs = np.array([z["mean"] for z in q])
err = np.array([z["total"] for z in q])
s = review["ir"][0]["solution"]
pr = review["ir"][0]["prediction"]
star = np.array(pr["star"])
warm = np.array(pr["mean"])
width = np.sqrt(np.diag(pr["template_cov"]))
a.fill_between(wave, star + warm - width, star + warm + width, color=teal, alpha=0.14, lw=0)
ir = np.array([2.201, 3.353, 4.603])
a.plot(wave, star, color=muted, ls=":", lw=2, label="Star alone")
a.plot(wave, star + warm, color=teal, lw=2.4, label="Star + warm continuum")
a.plot(
    ir,
    np.array(s["star"]) + s["dwarf"]["model"],
    color=gold,
    marker="s",
    mfc="white",
    ms=5,
    ls="--",
    lw=1.7,
    label="Star + typical L2 dwarf",
)
a.errorbar(
    ir,
    s["observed"],
    s["error"],
    color=violet,
    marker="D",
    mfc="white",
    mew=1.5,
    ms=5.1,
    ls="none",
    label="UKIDSS + WISE",
    capsize=2.3,
)
a.errorbar(
    wave[:-1],
    obs[:-1],
    err[:-1],
    color=ink,
    marker="o",
    ms=4.3,
    lw=1.25,
    ls="none",
    label="SPHEREx",
    capsize=2.5,
    zorder=4,
)
a.errorbar(
    wave[-1],
    obs[-1],
    err[-1],
    fmt="o",
    mfc="white",
    mec=ink,
    ms=6,
    mew=1.5,
    color=ink,
    capsize=2.5,
    zorder=5,
    label="Raw WCS only",
)
a.scatter(wave[5:8], obs[5:8], facecolors="none", edgecolors=teal, s=128, lw=1.25, zorder=6)
a.set(xlim=(0.67, 5.0), ylim=(0, 265), xlabel="Wavelength (μm)", ylabel="Flux density (μJy)")
a.legend(
    loc="upper left", fontsize=8.9, ncol=2, columnspacing=1.15, borderpad=0.22, handlelength=2.3
)
title(
    0.542,
    0.476,
    "D",
    "Does the glow move with the star?",
    "One fixed contaminant fits worse. Larger errors narrow the gap.",
)
a = axes(0.588, 0.168, 0.363, 0.237)
test = review["tracking"]
pm = np.array(test["star"])
observed = pm + np.array(test["offset"])
blend = pm + np.array(test["reference"]["frac"])[:, None] * (
    np.array(test["reference"]["best_position"]) - pm
)
errors = np.sqrt(
    np.diag(test["base_cov"]).reshape(4, 2) + np.array(test["reference"]["floors"])[:, None] ** 2
)
last = d["spherex"]["centroid"]["red"]["passes"][2]["offset"]
a.errorbar(
    *(pm[-1] + last),
    xerr=np.sqrt(d["spherex"]["centroid"]["red"]["passes"][2]["cov"][0][0] + 0.12**2),
    yerr=np.sqrt(d["spherex"]["centroid"]["red"]["passes"][2]["cov"][1][1] + 0.12**2),
    ecolor="#C88B62",
    lw=0.85,
    marker="x",
    linestyle="none",
    ms=6,
    mew=1.6,
    color="#B95018",
    label="Last pass only",
)
a.scatter(*observed[1:3].T, color=violet, s=17, zorder=5, label="WISE means")
for i in [1, 2]:
    a.errorbar(
        *observed[i],
        xerr=errors[i, 0],
        yerr=errors[i, 1],
        color=violet,
        fmt="none",
        capsize=2,
        zorder=3,
    )
for i, (pt, txt) in enumerate(zip(observed[[0, 3]], ["UKIDSS  2005", "SPHEREx  2025–26"])):
    a.errorbar(
        *pt,
        xerr=errors[3 * i, 0],
        yerr=errors[3 * i, 1],
        fmt="o",
        ms=5.7,
        color=ink,
        capsize=2.5,
        zorder=4,
        label="Infrared position" if i == 0 else None,
    )
    a.text(pt[0] + [0.02, -0.97][i], pt[1] + [0.18, -0.50][i], txt, fontsize=9.6, fontweight="bold")
a.plot(*pm.T, "o-", color=teal, mfc="white", mew=1.9, lw=1.9, label="Gaia motion")
a.plot(*blend.T, "s", color=gold, mfc="white", mew=1.5, lw=1.6, label="One fixed blend")
a.set(
    xlim=(-1.56, 1.56),
    ylim=(-0.97, 0.97),
    xlabel="East of the 2016 position (arcsec)",
    ylabel="North (arcsec)",
)
a.set_aspect("equal", adjustable="box")
a.xaxis.set_major_locator(MultipleLocator(0.5))
a.legend(loc="lower right", fontsize=8.6, borderpad=0.15)
rule(0.092)

title(
    0.054,
    0.060,
    "E",
    "What each calcium line contributes",
    "Shading marks the suspect interval omitted in a separate fit.",
)
for i, lab in enumerate(["8500 Å", "8544 Å", "8665 Å"]):
    ax = axes(0.096 + i * 0.136, -0.238, 0.124, 0.218)
    keep = np.array(r["j"]) == i
    if i == 1:
        ax.axvspan(
            *((np.array([8543, 8557.6]) / 8544.44 - 1) * 299792.458), color=gold, alpha=0.12, lw=0
        )
        ax.text(0.95, 0.06, "Mask test", fontsize=8, color=gold, ha="right", transform=ax.transAxes)
    ax.axhline(1, ls=":", lw=1, color=muted)
    ax.errorbar(
        v[keep],
        1 + y[keep],
        np.sqrt(np.diag(cov))[keep],
        fmt="o",
        color=ink,
        ms=3,
        ecolor="#7995A7",
        lw=1,
        capsize=1.3,
    )
    for prediction, col, style in [
        (model["pred"]["annulus"], teal, "-"),
        (review["magnetic"]["main"]["pred"], gold, "--"),
    ]:
        ax.plot(v[keep], 1 + np.array(prediction)[keep], c=col, ls=style, lw=1.6)
    ax.set(xlim=(-750, 750), xticks=[-500, 0, 500], ylim=(0.39, 2.14))
    ax.text(0.5, 0.96, lab, transform=ax.transAxes, ha="center", va="top", weight="bold")
    if i:
        ax.tick_params(axis="y", labelleft=False)
    else:
        ax.set_ylabel("Flux / local continuum")
    if i == 1:
        ax.set_xlabel("Line-of-sight velocity (km/s)")
title(
    0.542,
    0.060,
    "F",
    "Can one flat disk explain the glow?",
    "A hotter star permits a steeper tilt. The gas inclination is unknown.",
)
ax = axes(0.588, -0.238, 0.363, 0.218)
for ix, color, style, label in [(0, teal, "-", "14,000 K star"), (3, gold, "--", "19,510 K star")]:
    curve = review["ir"][ix]["geometry"]["passive"]
    ax.plot(
        [q["deg"] for q in curve],
        [q["chi2"] for q in curve],
        color=color,
        ls=style,
        lw=2,
        label=label,
    )
ax.axhline(
    review["ir"][0]["geometry"]["free"]["chi2"], ls=":", lw=1.6, c=violet, label="Free warm source"
)
ax.set(
    yscale="log",
    ylim=(0.63, 360),
    xlim=(0, 90),
    xticks=np.arange(0, 91, 15),
    yticks=[1, 3, 10, 30, 100, 300],
    yticklabels=["1", "3", "10", "30", "100", "300"],
    xlabel="Tilt from face-on (degrees)",
    ylabel="Fit error  χ²  (lower is better)",
)
ax.legend(loc="upper left", fontsize=8.9)
rule(-0.323)
text(0.055, -0.353, "What would settle it?", 11.7, ink, "bold")
text(
    0.20,
    -0.353,
    "Repeat the calcium spectrum and resolve the infrared source. One night cannot establish a stable gas disk.",
    10.6,
)
text(
    0.055,
    -0.385,
    "Bars show one error scale. Panels A, B and E share one Sloan visit. Madurga Favieres and colleagues first flagged the infrared excess in 2024.",
    9.4,
    muted,
)
fig.savefig(HERE / "debris.png", dpi=156, metadata={"Software": "astronomy-research"})
