"""One-field visual summary from the archived numbers only."""

import json
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Wedge

HERE = Path(__file__).parent
ink = "#192B41"
dim = "#53687A"
warm = "#BA4225"
teal = "#01796F"
cold = "#4355A0"
pale = "#DFE6EA"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": dim,
        "xtick.color": dim,
        "ytick.color": dim,
        "axes.edgecolor": pale,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.axisbelow": True,
        "legend.frameon": False,
        "axes.labelpad": 6,
    }
)


def panel(box, title, sub):
    ax = fig.add_axes(box)
    ax.text(0, 1.16, title, transform=ax.transAxes, size=14, weight="bold")
    ax.text(0, 1.055, sub, transform=ax.transAxes, size=10, color=dim)
    ax.tick_params(length=0, pad=6)
    ax.grid(axis="y", color=pale)
    return ax


r = json.loads((HERE / "evidence.json").read_text(encoding="utf8"))
fig = plt.figure(figsize=(14, 10), facecolor="white")
fig.text(0.055, 0.946, "Is one star lighting up the other?", weight="bold", size=23)
fig.text(
    0.055,
    0.90,
    "MGAB-V1222   /   Probable close binary. Heating is suggestive. A 6.24-hour orbit remains possible.",
    size=13,
    color=dim,
)
fig.add_artist(Line2D([0.055, 0.947], [0.878, 0.878], color=pale))
A = panel(
    [0.082, 0.54, 0.387, 0.225],
    "A   Could heating explain the wave?",
    "Illustrative view in the orbital plane. Sizes and inclination unknown.",
)
A.set(xlim=(0, 10), ylim=(-0.1, 4.05))
A.set_aspect("equal", adjustable="box")
A.axis("off")
for center, a, b, tag, label in [
    (2.25, 3.45, 1.12, "Faintest", "Cool side toward us"),
    (7.68, 6.50, 8.86, "Brightest", "Hot side toward us"),
]:
    A.text(center, 3.62, tag, ha="center", weight="bold", size=13)
    A.add_patch(Circle((a, 2.22), 0.31, facecolor="#C3DFF4", edgecolor=cold, lw=1.8))
    A.add_patch(Circle((b, 2.22), 0.73, facecolor=ink))
    angle = -90 if b < a else 90
    A.add_patch(Wedge((b, 2.22), 0.73, angle, angle + 180, fc="#F78951"))
    for dv in [-0.22, 0, 0.22]:
        sign = np.sign(b - a)
        A.annotate(
            "",
            xy=(b - 0.78 * sign, 2.22 + dv),
            xytext=(a + 0.34 * sign, 2.22 + dv),
            arrowprops=dict(arrowstyle="->", color=warm, lw=1.2),
        )
    A.text(center, 0.87, label, ha="center", size=11, color=dim)
A.text(5, 0.05, "←   Observer to the left in both sketches", color=dim, ha="center", size=10)
B = panel(
    [0.563, 0.54, 0.382, 0.225],
    "B   Which star varies at this period?",
    "ZTF red light, folded at the fixed phase. Bars group observations by day.",
)
ph = np.linspace(0, 1, 201)
for oid, label, color, mark in [
    ("411204100011640", "MGAB-V1222", teal, "o"),
    ("411204100011642", "Neighbor 5.9″ west", dim, "s"),
]:
    s = r["light"]["ZTF"][oid]
    b = s["bins"]
    xx = [v["phase"] for v in b]
    yy = [-v["mag"] * 1000 for v in b]
    B.errorbar(
        xx,
        yy,
        [v["err"] * 1000 for v in b],
        fmt=mark,
        label=label,
        ms=5.5,
        color=color,
        mec="white",
        mew=0.6,
        capsize=2.5,
    )
    B.plot(ph, -s["amplitude"] * np.cos(2 * np.pi * ph) * 1000, c=color, lw=1.6)
B.set(
    xlabel="Fraction of the cycle from faintest light",
    ylabel="Brighter ↑  (millimagnitudes)",
    xlim=(-0.035, 1.01),
    ylim=(-135, 162),
)
B.legend(loc="upper center", ncol=2, fontsize=9.5, columnspacing=1.2, handletextpad=0.25)
C = panel(
    [0.10, 0.115, 0.368, 0.25],
    "C   The bright line moves to the blue",
    "All 11 Sloan spectra. Orange shows excess Hα in units of pixel noise.",
)
C.grid(False)
data = r["rows"]
tests = r["Ha"]["tests"]
v = np.arange(-420, 421, 6)
ticks = []
names = []
for i, (s, z) in enumerate(zip(data, r["Ha"]["points"])):
    y = i + sum(int(i >= k) * 0.55 for k in [2, 4, 8])
    ticks.append(y)
    names.append(str(s["exp"]))
    native = np.array(z["sample_v"])
    resid = np.array(z["residual"]) / np.array(z["noise"])
    val = np.interp(v, native, resid)
    val[np.min(np.abs(v[:, None] - native), axis=1) > 45] = np.nan
    C.imshow(
        val[None, :],
        extent=[v[0], v[-1], y + 0.46, y - 0.46],
        aspect="auto",
        interpolation="nearest",
        cmap=LinearSegmentedColormap.from_list("s", [pale, "#fcfcfb", "#F2995B", "#A83216"]),
        vmin=-2,
        vmax=6,
    )
    if i in [0, 2, 4, 8]:
        C.text(441, y + 0.42, str(s["day"]), va="center", color=dim, size=9)
C.set(
    yticks=ticks,
    yticklabels=names,
    ylim=(ticks[-1] + 0.55, -0.7),
    xlim=(-420, 420),
    xlabel="Line velocity (km/s)   ·   zero shown dashed",
    ylabel="Exposure",
)
C.tick_params(axis="y", labelsize=8.5)
C.axvline(0, c=ink, ls="--", alpha=0.7, lw=0.95)
C.text(441, -0.62, "MJD", color=dim, fontsize=8.2)
D = panel(
    [0.577, 0.115, 0.368, 0.25],
    "D   Which orbit fits the line?",
    "Solid fits span the strong peaks. Dashes extend beyond them.",
)
k = tests["all_35"]["K"]
g = tests["all_35"]["gamma"]
sin = np.sin(2 * np.pi * ph)


def trace(x, y, color, label):
    observed = (x >= 0.35) & (x <= 0.64)
    D.plot(x, np.where(observed, y, np.nan), c=color, lw=2, label=label)
    D.plot(x, np.where(observed, np.nan, y), c=color, lw=1.25, ls="--", alpha=0.72)


for lo, hi in [(-0.02, 0.35), (0.64, 1.02)]:
    D.axvspan(lo, hi, color=pale, alpha=0.24, lw=0)
trace(ph, g[2] + k[2] * sin, warm, "Hα · 3.12 h")
D.fill_between(
    ph,
    g[1] + k[2] * sin - abs(sin) * np.where(sin >= 0, k[2] - k[1], k[3] - k[2]),
    g[3] + k[2] * sin + abs(sin) * np.where(sin >= 0, k[3] - k[2], k[2] - k[1]),
    color=warm,
    alpha=0.12,
)
a = r["absorption"]["650"]
b = a["fits"]["1_locked_35"]
x, y = b["b"]
sx, sy = b["sd"]
trace(ph, x - y * sin, cold, "Wings · 3.12 h")
D.fill_between(
    ph, x - y * sin - sx - abs(sin) * sy, x - y * sin + sx + abs(sin) * sy, color=cold, alpha=0.11
)
# The strong sequences have odd cycle index. Use that parity, not a
# mixture of opposite velocities folded on the shorter brightness cycle.
odd = r["scrutiny"]["alias"]["reference"]["long"]["new_night"][13:]
px = np.array([p["cycle"] - 1 for p in odd])
pv = np.array([p["v"] for p in odd])
xx = np.linspace(px.min(), px.max(), 321)
trace(xx, np.interp(xx, px, pv[:, 2]), teal, "Hα · 6.24 h¹")
D.fill_between(px, pv[:, 1], pv[:, 3], color=teal, alpha=0.15)
for q, z, line in zip(data, a["points"], r["Ha"]["points"]):
    if q["keep"] and z:
        D.errorbar(
            q["phase"],
            z["v"],
            np.sqrt(z["e"] ** 2 + 35**2 + 25**2),
            fmt="o",
            color=cold,
            ms=5,
            mec="white",
            mew=0.65,
            lw=1,
            capsize=2,
        )
    if line["peak_logLR"] > 10:
        err = np.hypot(35.0, (line["v84"] - line["v16"]) / 2)
        D.errorbar(
            q["phase"],
            line["v_peak"],
            err,
            ms=10 if q["exp"] == 326388 else 6.2,
            color=warm,
            fmt="*" if q["exp"] == 326388 else "D",
            mec="white",
            mew=0.65,
            capsize=2,
            lw=1,
            zorder=4,
        )
D.set(
    xlabel="Fraction of the cycle from faintest light",
    ylabel="Receding ↑  (km/s)",
    ylim=(-635, 655),
    xlim=(-0.02, 1.02),
)
D.legend(
    loc="upper center",
    ncol=3,
    fontsize=9.0,
    columnspacing=0.75,
    handlelength=1.4,
    handletextpad=0.3,
)
fig.text(
    0.055,
    0.029,
    "D   Star symbol marks 326388. Seven Hα peaks shown. ¹ Odd cycle, 5-minute prediction from the last three nights. The 3.12 h fits use all four nights.",
    size=9.6,
    color=dim,
)
# Make room for the retrospective tests at the original physical panel scale.
fig.set_size_inches(14, 14.15)
for axis in fig.axes:
    l, b, w, h = axis.get_position(original=True).bounds
    axis.set_position([l, (10 * b + 4.15) / 14.15, w, 10 * h / 14.15])
for label in fig.texts:
    x0, y0 = label.get_position()
    label.set_position((x0, (10 * y0 + 4.15) / 14.15))
fig.artists[0].set_ydata([(10 * 0.878 + 4.15) / 14.15] * 2)
z = r["scrutiny"]["alias"]
E = panel(
    [0.10, 0.076, 0.368, 0.151],
    "E   Would the velocity reverse next cycle?",
    "5-minute spectra predicted from the last three nights. Bars show 95%.",
)
E.axhline(0, c=dim, lw=0.8)
E.axvspan(1.5, 3.5, color=pale, alpha=0.36)
for key, color, dx, mark, tag in [
    ("short", warm, -0.09, "o", "3.12 h"),
    ("long", teal, 0.09, "D", "6.24 h"),
]:
    rows = z["reference"][key]["new_night"]
    vv = np.array([q["v"] for q in rows if q["cycle"] in [0.25, 0.75, 1.25, 1.75]])
    E.errorbar(
        np.arange(4) + dx,
        vv[:, 2],
        np.array([vv[:, 2] - vv[:, 0], vv[:, 4] - vv[:, 2]]),
        color=color,
        fmt=mark,
        ms=6,
        mew=1,
        capsize=3,
        lw=1.3,
        label=tag,
    )
E.set(
    xlim=(-0.5, 3.5),
    ylim=(-750, 945),
    xticks=range(4),
    xticklabels=["0.25", "0.75", "1.25", "1.75"],
    yticks=[-600, -300, 0, 300, 600],
    xlabel="Brightness cycles from a minimum like the first night’s",
    ylabel="Receding ↑  (km/s)",
)
E.legend(loc="upper center", fontsize=9.5, ncol=2)
F = panel(
    [0.637, 0.076, 0.308, 0.151],
    "F   Which spectra matter most?",
    "Free velocity phase. Positive scores favor 3.12 h.",
)
F.grid(False)
F.axvline(0, c=dim, lw=1.0)
for key, col, offset, symbol, label in [
    ("reference", teal, -0.09, "o", "Reference"),
    ("loose", warm, 0.09, "D", "Larger errors + sky"),
]:
    val = z[key]["delta"]
    F.scatter(
        [
            val["logZ"],
            val["first_intermittent"],
            *val["omit"].values(),
            val["minus388"],
            val["minus388_no_first"],
        ],
        np.arange(8) + offset,
        c=col,
        marker=symbol,
        s=32,
        label=label,
        zorder=4,
    )
F.set(
    xlim=(-1.25, 5.15),
    ylim=(7.65, -2.1),
    yticks=range(8),
    yticklabels=[
        "All four nights",
        "Line may vanish²",
        "Omit 59273",
        "Omit 59274",
        "Omit 59275",
        "Omit 59293",
        "Omit 326388",
        "Omit 326388 + 59273",
    ],
    xlabel="Log evidence for 3.12 h minus 6.24 h",
)
F.tick_params(axis="y", labelsize=9.5)
F.legend(loc="upper center", fontsize=9.1, ncol=2, columnspacing=1, handletextpad=0.25)
fig.text(
    0.055,
    0.014,
    "E   Conditional predictions, excluding MJD 59273. The line may be too faint to measure.      ² F   Equal prior odds of no narrow line on 59273.",
    size=9.6,
    color=dim,
)
fig.savefig(HERE / "binary.png", dpi=170)
plt.close(fig)
