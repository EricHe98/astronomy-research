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
fig = plt.figure(figsize=(14, 10.15), facecolor="white")


def rule(y):
    fig.add_artist(Line2D([0.054, 0.961], [y, y], transform=fig.transFigure, color=grid, lw=1.0))


def text(x, y, t, sz=10, c=ink, weight="normal"):
    fig.text(x, y, t, fontsize=sz, color=c, fontweight=weight, va="center")


def title(x, y, l, t, sub):
    text(x, y, l, 12, teal, "bold")
    text(x + 0.024, y, t, 13, ink, "bold")
    text(x, y - 0.025, sub, 9.6, muted)


def axes(x, y, w, h):
    a = fig.add_axes([x, y, w, h])
    a.grid(axis="y", color=grid, lw=0.7)
    a.set_axisbelow(True)
    return a


text(0.054, 0.961, "J0413+0721    /    Probable warm debris around a white dwarf", 19, ink, "bold")
text(
    0.055,
    0.926,
    "Calcium emits and absorbs light. A second telescope sees the extra infrared glow expected from warm dust.",
    11.6,
    muted,
)
cart = fig.add_axes([0.813, 0.915, 0.145, 0.08])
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
    "Sloan, 1 November 2024. The broad calcium trough is resolved.",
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
    a.set_ylim(0.27, 1.29)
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
    "Broad emission at three calcium lines",
    "One Sloan night. Other split-line shapes also fit the peaks.",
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
    label="Sloan, 3 lines stacked",
    zorder=4,
)
for k, c, style, label in [
    ("annulus", teal, "-", "Orbiting ring"),
    ("triplet", gold, "--", "Symmetric split"),
    ("paschen", violet, ":", "Hydrogen"),
]:
    b.plot(vx, 1 + L @ np.array(model["pred"][k]), ls=style, c=c, lw=2, label=label)
b.set(xlim=(-740, 740), xlabel="Line-of-sight velocity (km/s)", ylabel="Flux / local continuum")
b.set_ylim(min(0.89, b.get_ylim()[0] - 0.015), b.get_ylim()[1] + 0.17)
b.legend(ncol=2, loc="upper center", columnspacing=1.4, handlelength=2.3, borderpad=0.19)
rule(0.508)
title(
    0.054,
    0.476,
    "C",
    "A second telescope sees the infrared rise",
    "SPHEREx, three sky passes in 2025–26. Models use older data.",
)
a = axes(0.096, 0.168, 0.38, 0.237)
q = d["spherex"]["bins"]
wave = np.array([z["wl"] for z in q])
obs = np.array([z["mean"] for z in q])
err = np.array([z["total"] for z in q])
s = d["photometry"]["solutions"][0]
star = np.array(d["forecast"][0]["star"])
warm = np.array(d["forecast"][0]["warm"])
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
    wave,
    obs,
    err,
    color=ink,
    marker="o",
    ms=4.3,
    lw=1.25,
    ls="none",
    label="SPHEREx",
    capsize=2.5,
    zorder=4,
)
a.set(xlim=(0.67, 5.0), ylim=(0, 238), xlabel="Wavelength (μm)", ylabel="Flux density (μJy)")
a.legend(
    loc="upper left", fontsize=8.9, ncol=2, columnspacing=1.15, borderpad=0.22, handlelength=2.3
)
title(
    0.542,
    0.476,
    "D",
    "Does the glow move with the star?",
    "Two decades of motion favor a shared source. A blend remains possible.",
)
a = axes(0.588, 0.168, 0.363, 0.237)
uk = d["ukidss"]
sp = d["spherex"]["centroid"]["red"]
test = d["position_test"]
pm = np.array([uk["propagated"], test["propagated_red"]])
observed = pm + np.array([uk["offset"], sp["offset"]])
blend = pm + np.array([0.67, 0.87])[:, None] * (np.array(test["reference"]["best_static"]) - pm)
errors = np.sqrt(
    [np.diag(uk["cov"]) + 0.06**2, np.diag(sp["cov"]) + np.array(sp["jack"]) ** 2 + 0.12**2]
)
for i, (pt, txt) in enumerate(zip(observed, ["UKIDSS  2005", "SPHEREx  2025–26"])):
    a.errorbar(
        *pt,
        xerr=errors[i, 0],
        yerr=errors[i, 1],
        fmt="o",
        ms=5.7,
        color=ink,
        capsize=2.5,
        zorder=4,
        label="Infrared position" if i == 0 else None,
    )
    a.text(pt[0] + [0.02, 0.07][i], pt[1] + [0.18, -0.27][i], txt, fontsize=9.6, fontweight="bold")
a.plot(*pm.T, "o-", color=teal, mfc="white", mew=1.9, lw=1.9, label="Gaia motion")
a.plot(*blend.T, "s--", color=gold, mfc="white", mew=1.5, lw=1.6, label="Best fixed blend")
a.set(
    xlim=(-1.56, 1.56),
    ylim=(-0.97, 0.97),
    xlabel="East of the 2016 position (arcsec)",
    ylabel="North (arcsec)",
)
a.set_aspect("equal", adjustable="box")
a.xaxis.set_major_locator(MultipleLocator(0.5))
a.legend(loc="upper left", fontsize=9.1, borderpad=0.15)
rule(0.092)
text(0.055, 0.062, "What would settle it?", 11.7, ink, "bold")
text(
    0.20,
    0.062,
    "Repeat the calcium spectrum and resolve the infrared source. One night cannot establish a stable gas disk.",
    10.6,
)
text(
    0.055,
    0.031,
    "Errors show one noise scale. Optical panels share the discovery spectrum. The 2024 infrared selection was published by Madurga Favieres and colleagues.",
    9.4,
    muted,
)
fig.savefig(HERE / "debris.png", dpi=156, metadata={"Software": "astronomy-research"})
