"""Rebuild the comparison directly from the registered electron samples."""

import contextlib
import io

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import AsinhNorm
from matplotlib.patches import Circle

from physics import bb
from verify import V, contrasts, fading, old_light, replay

ink = "#142c40"
faint = "#486274"
green = "#027469"
amber = "#a3500b"
violet = "#795589"
plt.rcParams.update(
    {
        "font.size": 11,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a6b9bc",
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": faint,
        "ytick.color": faint,
    }
)
with contextlib.redirect_stdout(io.StringIO()):
    R, M, tests = replay()
field = pd.read_csv("field.csv.gz")
ids = field[
    (field.kind == "star") & (field.band == "2016-F555W") & (field.flux < 100)
].id.values
fig = plt.figure(figsize=(13.8, 8.65), facecolor="white")
fig.text(
    0.054,
    0.949,
    "SN 2012Z   /   What was still shining nearly 14 years later?",
    size=21,
    weight="bold",
)
fig.text(
    0.055,
    0.907,
    "Hubble still sees a source. Its green light falls between the two earlier levels, with no large new rise.",
    size=13,
    color=faint,
)
gs = fig.add_gridspec(
    1, 4, left=0.055, right=0.973, bottom=0.543, top=0.836, wspace=0.10
)
for i, (date, title) in enumerate(
    zip(
        ["2005", "2019", "2025", "diff"],
        [
            "A    Before  ·  2005",
            "B    February 2019",
            "C    October 2025",
            "D    2025 minus 2019",
        ],
        strict=True,
    )
):
    ax = fig.add_subplot(gs[0, i])
    if i < 3:
        a = M[date + "-" + V]
        kw = {"norm": AsinhNorm(linear_width=2, vmin=-1, vmax=15), "cmap": "magma"}
    else:
        a = M["2025-" + V] - M["2019-" + V]
        kw = {"vmin": -3, "vmax": 3, "cmap": "RdBu_r"}
    im = ax.imshow(
        a,
        origin="lower",
        extent=[-0.408333, 0.408333, -0.408333, 0.408333],
        interpolation="bilinear",
        **kw,
    )
    ax.set_xlim(0.38, -0.38)
    ax.set_ylim(-0.38, 0.38)
    ax.set_axis_off()
    ax.set_title(title, loc="left", pad=10, fontsize=11.7, weight="bold")
    col = "#6df7ec" if i < 3 else ink
    ax.add_patch(Circle((0, 0), 0.0825, fill=False, color=col, lw=1.4))
    if i == 0:
        ax.plot([0.325, 0.125], [-0.313, -0.313], lw=2, c="white")
        ax.text(0.225, -0.286, "0.2″", ha="center", c="white", size=10)
        ax.text(0.33, 0.30, "N↑  E←", color="white", size=9.5)
    if i == 1:
        ax.annotate(
            "S5",
            xy=(0.206, 0),
            xytext=(0.27, 0.207),
            arrowprops={"arrowstyle": "-", "color": "white"},
            color="white",
            weight="bold",
        )
    if i == 2:
        ax.annotate(
            "SN site",
            xy=(0, 0.083),
            xytext=(-0.07, 0.232),
            arrowprops={"arrowstyle": "-", "color": col},
            color=col,
            weight="bold",
        )
fig.text(
    0.065,
    0.509,
    "A–C   Same F555W scale (−1 to 15 nJy per 50 mas square). Circles mark the 2013 position.",
    color=faint,
    size=10,
)
fig.text(0.742, 0.509, "Blue dims  /  red brightens  ·  ±3 nJy", color=faint, size=10)


def axes(rect, title):
    a = fig.add_axes(rect)
    a.grid(axis="y", color="#dce5e7", lw=0.8)
    a.set_axisbelow(True)
    a.set_title(title, loc="left", size=13, weight="bold", pad=13)
    return a


ax = axes([0.085, 0.118, 0.39, 0.305], "E    Green light at the explosion site")
for key, c in [("pre", violet), ("2019", amber)]:
    q = R[key + "-" + V]
    v = q["f"][0]
    sig = q["s"]
    ax.axhspan(v - sig, v + sig, color=c, alpha=0.10)
    ax.axhline(v, color=c, ls="--", lw=1.2)
    ax.text(
        2.68,
        v + 1.4,
        "Old level" if key == "pre" else "2019 level",
        color=c,
        size=10,
        ha="right",
    )
for i, key in enumerate(("pre", "2016", "2019", "2025")):
    q = R[key + "-" + V]
    ax.errorbar(
        i,
        q["f"][0],
        q["s"],
        fmt="o",
        ms=8,
        c=green if i == 3 else ink,
        elinewidth=2,
        capsize=4,
        zorder=5,
    )
    ax.text(
        i,
        14.6 if i == 0 else q["f"][0] + q["s"] + 3,
        f"{q['f'][0]:.1f}",
        ha="center",
        weight="bold",
        size=10,
    )
ax.set_xticks(range(4), ["2005–06", "2016", "2019", "2025"])
ax.set_ylabel("F555W flux density (nJy)")
ax.set_xlim(-0.38, 3.4)
ax.set_ylim(9, 89)
ax.text(0.24, 34.1, "35 nJy from published ratio", color=violet, size=9.4)
ax.plot([-0.18, 0.18], [old_light(R)[0][1]] * 2, color=violet, lw=2.0)
ax = axes([0.571, 0.118, 0.398, 0.305], "F    Fading light can hide a hot star")
ax.axhline(0, color=faint, lw=1.3, ls="--")
x = np.arange(3)
for mode, off, col, mk, lab in [
    ("flux", -0.065, green, "o", "Star fit"),
    ("ap", 0.065, ink, "s", "Aperture difference"),
]:
    d, c, _ = contrasts(R, field, mode, ids, "2019")
    ax.errorbar(
        x + off, d, np.sqrt(np.diag(c)), fmt=mk, color=col, ms=6, capsize=4, label=lab
    )
hot = 25 * bb() / bb()[1]
change, cov, _ = contrasts(R, field, "flux", ids, "2019")
frac, cost, rival = fading(R, change, cov, hot)
_, kept_cost, kept = fading(R, change, cov, hot, keep_old=True)
for y, dx, marker, c, label in [
    (hot, 0, "D", amber, "2019 unchanged"),
    (rival, 0.19, "^", violet, f"All fades to {100 * frac:.0f}% (χ² {cost:.1f})"),
    (kept, -0.19, "v", "#225f9b", f"S1 kept (χ² {kept_cost:.1f})"),
]:
    ax.scatter(
        x + dx,
        y,
        s=63,
        marker=marker,
        facecolor="white",
        edgecolor=c,
        lw=1.7,
        zorder=3,
        label=label,
    )
ax.text(
    -0.29,
    37,
    "All three models add the same 20,000 K star",
    color=ink,
    weight="bold",
    size=10,
)
ax.set_xticks(x, ["Blue  ·  F435W", "Green  ·  F555W", "Red  ·  F814W"])
ax.set_ylabel("2025 − 2019 (nJy)")
ax.set_xlim(-0.41, 2.4)
ax.set_ylim(-65, 46)
ax.legend(
    loc="lower center",
    frameon=False,
    ncol=2,
    fontsize=8.7,
    handlelength=1.3,
    columnspacing=1.4,
)
fig.text(
    0.055,
    0.033,
    "E   Epoch errors include visit scatter and registration.     F   Both methods use the same frames. Bars include the scatter of 82 nearby stars.",
    color=faint,
    size=10,
)
fig.savefig("light.png", dpi=185, facecolor="white")
