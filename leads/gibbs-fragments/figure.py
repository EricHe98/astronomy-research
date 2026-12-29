"""The same angular scale for all three enlargements. East is positive in data."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import map_coordinates

import peaks as pk
import mutual
from verify import B_RANGE, BRANCHES, CHECKS, Analysis, Orbit, fixed, points, score

ink = "#102e44"
note = "#435d6d"
early = "#a84610"
late = "#10658c"
obs = "#007961"
gold = "#ffdc72"
ice = "#82f2df"
cmap = LinearSegmentedColormap.from_list(
    "night", ["#061120", "#0e1b30", "#1e3b53", "#708eab", "#d1e7f4", "#ffffff"]
)
cmap.set_bad("#202127")
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": note,
        "ytick.color": note,
    }
)
fig = plt.figure(figsize=(12, 8.6), facecolor="#fafaf7")


def text(x, y, t, sz=10, col=note, bold=False, **kw):
    fig.text(x, y, t, fontsize=sz, color=col, weight="bold" if bold else "normal", **kw)


def sky(ax, frame, axis, center, w, h):
    x = np.linspace(-w / 2, w / 2, round(w / 0.01) + 1)
    y = np.linspace(-h / 2, h / 2, round(h / 0.01) + 1)
    u = x[None, :] * axis[0] + y[:, None] * axis[1] + center[0]
    v = x[None, :] * axis[1] - y[:, None] * axis[0] + center[1]
    im = pk.bandpass(frame, 0.92) / pk.noise(frame)
    patch = map_coordinates(
        im, [pk.N + v / pk.STEP, pk.N - u / pk.STEP], order=1, cval=np.nan
    )
    ax.imshow(
        patch,
        origin="lower",
        extent=(-w / 2, w / 2, -h / 2, h / 2),
        vmin=-2.6,
        vmax=6.0,
        cmap=cmap,
        aspect="equal",
    )
    ax.set_axis_off()


def arrow(ax, x, label, dy=0.0):
    ax.annotate(
        label,
        (x, dy + 0.10),
        xytext=(x, dy + 0.32),
        ha="center",
        color=ice,
        fontsize=10,
        weight="bold",
        arrowprops={"arrowstyle": "-", "color": ice, "lw": 1.25},
    )


o = Orbit(end=CHECKS[-1] + 1)
text(
    0.045, 0.943, "Two faint knots trail the broken asteroid 331P/Gibbs", 21, ink, True
)
text(
    0.045,
    0.906,
    "Two peaks appear on the predicted line in May 2024. Their spacing leaves the breakup date open.",
    11,
)
text(
    0.045,
    0.86,
    "A    May 2024   /   28 exposures aligned on the asteroid",
    11,
    ink,
    True,
)
text(0.957, 0.86, "Along the debris trail  →", 10, ha="right")
v = pk.load("may")
q = pk.search(v)
pair = q[np.isfinite(q[:, 8:]).sum(1) >= 2][:2]
axis = fixed(o, "may")[0]
axis = axis / np.linalg.norm(axis)
ax = fig.add_axes([0.045, 0.636, 0.912, 0.209])
sky(ax, v[0], axis, axis * 4.37, 10.4, 1.69)
ax.text(-4.37, 0.55, "Primary", color="white", ha="center", weight="bold")
for j, pt in enumerate(pair[:, :2]):
    arrow(ax, pt @ axis - 4.37, ["Inner", "Outer"][j], 0.12)
ax.plot([-3.4, -2.4], [-0.55, -0.55], color="white", lw=2)
ax.text(-2.9, -0.43, "1″   ≈   1,850 km", color="white", ha="center", fontsize=9)
ax.text(
    4.98, -0.67, "West and slightly south  →", ha="right", color="white", fontsize=9
)
text(
    0.045,
    0.592,
    "B    The earlier pair and the two proposed matches at the same scale",
    11,
    ink,
    True,
)
text(0.957, 0.592, "Each enlargement is 2.4″ wide", 10, ha="right")
for j, k in enumerate(pk.PREFIX[:3]):
    ax = fig.add_axes([0.045 + 0.309 * j, 0.385, 0.294, 0.19])
    images = pk.load(k)
    b, *ds = fixed(o, k)
    unit = b / np.linalg.norm(b)
    if j < 2:
        _, x, y = pk.associations(pk.search(images), b, ds)[0][0]
        pts = np.stack([x[:2], y[:2]])
    else:
        pts = pair[:, :2]
    mid = pts.mean(0)
    sky(ax, images[0], unit, mid, 2.4, 1.1)
    for i, p in enumerate(pts):
        arrow(ax, (p - mid) @ unit, [["B", "C"], ["B", "C"], ["?", "?"]][j][i])
    sep = np.linalg.norm(pts[1] - pts[0])
    ax.text(
        -1.11,
        -0.44,
        ["Dec 2015", "Jul 2018", "May 2024"][j],
        color="white",
        weight="bold",
    )
    ax.text(1.11, -0.44, f"{sep:.2f}″", color=gold, weight="bold", ha="right")
text(
    0.045,
    0.359,
    "Filtered images in units of field scatter, clipped at −2.6 and +6. Dark gray marks missing support. July 2024 missed the predicted pair.",
    9,
)
rows = points(v, pair)


def chart(x, title, labels, ran, ticks):
    text(x, 0.301, title, 11, ink, True)
    ax = fig.add_axes([x + 0.119, 0.125, 0.30, 0.15], facecolor="#fafaf7")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_ylim(len(labels) - 0.45, -0.55)
    ax.set_xlim(*ran)
    ax.set_xticks(ticks)
    ax.grid(axis="x", color="#d5dde0", lw=1)
    ax.tick_params(length=0, pad=6, labelsize=9.5)
    ax.set_xlabel("Westward gap between peaks (arcsec)", labelpad=6, fontsize=9.5)
    return ax


left = chart(
    0.045,
    "C    May 2024  /  predictions from 2015–18",
    ["2011 split", "Observed", "2013 split"],
    (0.51, 1.11),
    [0.6, 0.7, 0.8, 0.9, 1],
)
right = chart(
    0.53,
    "D    21 Jan 2027  /  conditional on the match",
    ["2011 split","2011 + push","2013 + push","2013 split"],
    (1.5, 2.57),
    [1.6, 1.8, 2, 2.2, 2.4],
)


def err(ax, row, val, s, c, marker="o", hollow=False):
    ax.errorbar(
        val,
        row,
        xerr=s,
        color=c,
        fmt=marker,
        ms=7,
        elinewidth=2,
        capsize=4,
        mew=1.6,
        mfc="#fafaf7" if hollow else c,
    )


left.axvspan(
    -rows[-1, 1] - rows[-1, 3], -rows[-1, 1] + rows[-1, 3], color=obs, alpha=0.08
)
err(left, 1, -rows[-1, 1], rows[-1, 3], obs, "D")
coupled = mutual.compare(o,points(v,pair,"inner"),rows,BRANCHES,B_RANGE,CHECKS,scales=(1,))
for j, span in enumerate(BRANCHES):
    col = [early, late][j]
    _, p, e, *_ = score(o, rows, span)
    err(left,j*2-.16,-p[0],e[0],col,hollow=True)
    y,cy,_,_,u,cu=coupled[j]
    err(left,j*2+.16,-y[1,0],np.sqrt(cy[1,0,0]),col)
    err(right,3*j+.18,-u[0,1,0],np.sqrt(cu[0,1,0,0]),col)
    for force in [None, 4]:
        _, _, _, _, p, cov = Analysis(o, rows, force).solution(span, CHECKS)
        err(
            right,
            [[-.18, 1], [2.82, 2]][j][int(force is not None)],
            -p[0, 0],
            np.sqrt(cov[0, 0, 0]),
            col,
            hollow=True,
        )
text(
    0.045,
    0.023,
    "Filled circles include mutual gravity. Open circles omit it. Bars show local model errors or full orbit scatter. Push fits add a transverse force.",
    9,
)
fig.savefig("fragments.png", dpi=185, facecolor=fig.get_facecolor())
