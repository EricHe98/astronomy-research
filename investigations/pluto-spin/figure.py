"""Redraw from the frozen forecasts and the calibrated Hubble measurements."""

from judge import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

INK = "#132e46"
TEAL = "#007771"
RED = "#b14421"
GOLD = "#ecb857"
GRAY = "#506676"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.edgecolor": "#9fb0bb",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 10,
    }
)


def context(fig):
    ax = fig.add_axes([0.045, 0.46, 0.324, 0.388])
    z = measurements("field2")
    label = measurements("labels2")
    ax.imshow(
        z,
        cmap="magma",
        origin="lower",
        extent=(-3.62, 3.62, -3.42, 3.42),
        norm=LogNorm(0.14, 18),
    )
    ax.set(xticks=[], yticks=[])
    ax.set_title("A    The moons beside Pluto", fontsize=12)
    for name, x, y, dx, dy in [
        ("Pluto", 0, 0, 1.34, 0.38),
        ("Charon", -label[1], label[2], 1.02, -0.62),
        ("Nix", -label[3], label[4], 1.1, 0.65),
        ("Hydra", -label[5], label[6], 1.2, 0.18),
    ]:
        ax.annotate(
            name,
            (x, y),
            xytext=(x + dx, y + dy),
            color="white",
            weight="bold",
            fontsize=10.5,
            arrowprops=dict(arrowstyle="-", color="white", shrinkB=7, lw=0.9),
            ha="left",
            va="center",
        )
    ax.text(0.04, 0.94, "N ↑   E ←", transform=ax.transAxes, color="white", size=9)
    ax.plot([1.96, 2.96], [-2.84, -2.84], color="w", lw=2)
    ax.text(2.46, -2.6, "1″", color="w", ha="center")
    ax.text(
        0.045,
        0.045,
        "2018  /  WFC3",
        transform=ax.transAxes,
        color="white",
        fontsize=8.7,
    )


def repeat(ax, m):
    d = combine(m, ids=LATE)
    pars = read(1, m)
    p = pars["sine0"][0]
    t = d[:, 0] - T0
    a = np.linalg.norm(p[-2:])
    zero = np.angle(complex(*p[-2:])) / (2 * np.pi)
    x = (2 * t / p[1] - zero) % 1 - 0.5
    ph = X0(d, False) @ p[2:5]
    pred = forecast(m, d, "sine0", p)
    wob = forecast(m, d, "wobble0", pars["wobble0"][0])
    err = np.maximum(0.075, d[:, 5])

    def shifted(y):
        q = y.copy()
        for g in LATE:
            sel = d[:, 14] == g
            q[sel] += np.average((d[:, 1] - y)[sel], weights=err[sel] ** -2)
        return q

    off = shifted(pred) - pred
    y = ph + off - d[:, 1]
    model = ph + off - shifted(wob)
    u = np.linspace(-0.5, 0.5, 300)
    ax.plot(u, a * np.cos(2 * np.pi * u), color=TEAL, lw=2.2, zorder=2)
    ax.axhline(0, color="#afbfc8", lw=0.9)
    ax.scatter(x, model, marker="x", s=34, linewidths=1.3, c=RED, zorder=3)
    for i, mark, face in zip(LATE, ["o", "s"], [INK, "white"]):
        k = d[:, 14] == i
        ax.errorbar(
            x[k],
            y[k],
            err[k],
            fmt=mark,
            ms=5.7,
            mfc=face,
            mec=INK,
            color=INK,
            lw=1,
            capsize=2,
            zorder=4,
        )
    ax.set(
        xlim=(-0.52, 0.52),
        xticks=[-0.5, -0.25, 0, 0.25, 0.5],
        ylim=(-0.38, 0.38),
        yticks=[-0.3, -0.15, 0, 0.15, 0.3],
    )
    ax.grid(axis="y", alpha=0.22)
    ax.set_title(
        ("B    Nix" if not m else "C    Hydra") + f"   /   {len(d)} later visits",
        fontsize=12,
    )
    ax.set_xlabel("Brightness cycles from predicted peak")
    if not m:
        ax.set_ylabel("Brighter ↑     relative mag")


def trace(ax, m):
    d = combine(m, ids=IDS + LATE)
    p = read(1, m)["sine0"][0]
    out = []
    for pid in np.unique(d[:, 14]):
        v = d[d[:, 14] == pid]
        if len(v) < 6:
            continue
        dt = v[:, 0] - T0
        A = np.c_[np.ones(len(v)), sine(dt, 2 / p[1])]
        y = v[:, 1] - X0(v, False) @ p[2:5]
        b = np.linalg.lstsq(A, y, rcond=None)[0]
        noise = max(0.075**2, ((A @ b - y) ** 2).sum() / (len(y) - 3))
        cov = np.linalg.inv(A.T @ A)[1:, 1:] * noise
        amp = np.linalg.norm(b[1:])
        phase = np.angle(complex(*b[1:]) / complex(*p[-2:])) / (2 * np.pi)
        g = np.array([-b[2], b[1]]) / (2 * np.pi * amp**2)
        out.append(
            [
                Time(v[:, 0].mean(), format="mjd", scale="tdb").decimalyear,
                phase,
                np.sqrt(g @ cov @ g),
                amp,
            ]
        )
    rows = np.array(out)
    xx, yy, dy, amp = rows.T
    shift = 0.055 if m else -0.055
    ax.errorbar(
        xx + shift,
        yy,
        dy,
        color=RED if m else TEAL,
        marker="s" if m else "o",
        lw=1.45,
        markersize=6,
        fmt="",
        linestyle="none",
        capsize=3,
        label="Hydra" if m else "Nix",
    )
    return rows


def infrared(ax):
    d = external(1658, 0, measurements("other1658"))
    p = read(2, 0)
    # F090W is the dominant diagnostic. Center each curve on its own three-visit mean.
    # No line connects the intervening unobserved rotations.
    use = np.array([row["filter"] == "F090W" for row in list_of([1658])])
    v = d[use]
    x = np.arange(3)
    obs = v[:, 1]
    ax.set_title("F    Webb goes the other way", fontsize=11.5)
    ax.axhline(0, color="#ced7dd", lw=0.9)
    ax.errorbar(
        x, obs.mean() - obs, v[:, 5], fmt="o", color=INK, lw=1.1, capsize=3, ms=5.5
    )
    for model, offset, clr, mark in [
        ("sine0", -0.11, TEAL, "_"),
        ("wobble0", 0.11, RED, "x"),
    ]:
        q = forecast(0, v, model, p[model][0])
        ax.plot(
            x + offset,
            q.mean() - q,
            marker=mark,
            ms=10 if mark == "_" else 7,
            ls="none",
            mew=2,
            color=clr,
        )
    ax.set(
        xlim=(-0.4, 2.4),
        ylim=(-0.37, 0.36),
        xticks=x,
        xticklabels=["5", "8", "10"],
        xlabel="October 2022  /  UTC day",
        ylabel="Relative mag",
    )
    ax.text(
        0.03,
        0.94,
        "Nix  ·  0.90 μm",
        transform=ax.transAxes,
        va="top",
        fontsize=9.5,
        color=GRAY,
    )


def draw():
    fig = plt.figure(figsize=(14, 9), facecolor="white")
    fig.text(
        0.045,
        0.946,
        "Could we predict when Pluto’s moons would brighten?",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.045,
        0.914,
        "Clocks fitted to 2010–15 images face two later Hubble seasons. Nix keeps time better than the fitted wobble predicts.",
        fontsize=12,
        color=GRAY,
    )
    context(fig)
    for m in (0, 1):
        repeat(fig.add_axes([0.423 + m * 0.296, 0.548, 0.248, 0.30]), m)
    key = [
        Line2D([], [], ls="none", color=INK, marker="o", label="2018"),
        Line2D([], [], ls="none", color=INK, marker="s", mfc="white", label="2019"),
        Line2D([], [], lw=2, color=TEAL, label="Simple clock"),
        Line2D([], [], ls="none", color=RED, marker="x", label="Wobbling pole"),
    ]
    fig.legend(
        handles=key,
        loc="center",
        bbox_to_anchor=(0.697, 0.447),
        frameon=False,
        ncol=4,
        fontsize=10,
        columnspacing=1.5,
    )
    ax = fig.add_axes([0.405, 0.16, 0.285, 0.21])
    ax.set_title("E    When did the peaks arrive?", fontsize=11.5)
    ax.axvspan(2017, 2020, facecolor="#edf5f5")
    ax.axhline(0, color=GRAY, ls="--", lw=1.0)
    for m in (0, 1):
        trace(ax, m)
    ax.tick_params(labelsize=8.8)
    ax.set(
        xlim=(2009.9, 2020),
        ylim=(-0.218, 0.226),
        xticks=[2010.5, 2012.5, 2013.5, 2014.5, 2015.5, 2018.5, 2019.5],
        xticklabels=["2010", "2012", "2013", "2014", "2015", "2018", "2019"],
        ylabel="Late ↑     cycles",
    )
    ax.legend(loc="lower right", frameon=False, ncol=2, fontsize=8.5)
    ax.text(2017.15, 0.176, "Forecast test", fontsize=9, color=GRAY)
    ax.grid(axis="y", alpha=0.2)
    ax = fig.add_axes([0.067, 0.16, 0.252, 0.21])
    ax.set_title("D    Did the forecast help?", fontsize=11.5)
    for m in (0, 1):
        d = combine(m, ids=LATE)
        cost = compare(1, m, d)
        for j, (key, clr) in enumerate([("sine0", TEAL), ("wobble0", RED)]):
            score = cost[key][-4]
            r = 1 - m + 0.16 - j * 0.32
            ax.barh(r, score, color=clr, height=0.25)
            ax.text(
                score + (1 if score >= 0 else -1),
                r,
                f"{score:+.1f}",
                va="center",
                ha="left" if score >= 0 else "right",
                size=10,
            )
    ax.axvline(0, lw=0.85, color=GRAY)
    ax.set(
        yticks=[0, 1],
        yticklabels=["Hydra", "Nix"],
        xlim=(-16, 38),
        ylim=(-0.48, 1.52),
        xlabel="Improvement in weighted squared error",
    )
    ax.xaxis.set_major_locator(MultipleLocator(10))
    infrared(fig.add_axes([0.77, 0.16, 0.197, 0.21]))
    fig.text(
        0.045,
        0.081,
        "B–C    The two models keep their predicted phases. Each gets a yearly brightness offset. Bars include a 0.075 mag floor.",
        size=10,
        color=GRAY,
    )
    fig.text(
        0.045,
        0.055,
        "D    Each model is tested against its own sunlight correction with a yearly offset and slope.     E    One cycle is about half a turn. Years with fewer than six visits omitted.",
        size=9.3,
        color=GRAY,
    )
    fig.text(
        0.045,
        0.029,
        "F    Only three dates. Each series is centered on its own mean. Marks show the refitted clock (teal) and wobble (rust). Bars show visit errors before centering.",
        size=9.3,
        color=GRAY,
    )
    fig.savefig(ROOT / "clocks.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
