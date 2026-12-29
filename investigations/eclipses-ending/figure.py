"""One evidence plate. All models are evaluated at the actual observing times."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator
from verify import ROOT, events, TARGET
from compare import fixed_tests
from blocks import GROUPS, budget
from profiles import pulse
from injections import trials
from alternatives import physical_rival
from spectra import pairs, unpack, speedtest, measure, banks
from velocities import covariance
import sky

INK = "#15293d"
TEAL = "#007a71"
RED = "#be481d"
BLUE = "#315f9c"
MUTED = "#51667a"
PAPER = "#f9f9f5"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.edgecolor": "#b9c7ca",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.facecolor": PAPER,
        "figure.facecolor": PAPER,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "font.family": "DejaVu Sans",
        "axes.axisbelow": True,
    }
)


def heading(ax, letter, title):
    ax.set_title(letter + "   " + title, loc="left", weight="bold", fontsize=13, pad=12)
    ax.grid(axis="y", color="#d8e0df", lw=0.6)


def eclipse(ax, rec, fits, base):
    heading(ax, "B", "The seven reserved eclipses")
    stack = []
    for r, (_, _, pred, v, _) in zip(rec, fits):
        s, c, b, w, x, y, dt = r
        if s < 81:
            continue
        # Align on the measured centre for display only. Each profile gets
        # its own trend and amplitude at that centre. Scores refit centres.
        xx = x - v[0, 0]

        def model(h):
            p = pulse(xx, dt, h, 1.65)
            a = np.c_[np.ones(len(x)), x, -p]
            co = np.linalg.lstsq(a, y[:, 0], rcond=None)[0]
            return y[:, 0] - a[:, :2] @ co[:2], -p * co[-1]

        stack.append(np.c_[xx, model(v[0, 1])[0], model(pred)[1], model(base)[1]])
    centers = np.arange(-1.45, 1.46, 0.1)
    per = []
    for x in centers:
        per.append(
            np.array(
                [
                    row[abs(row[:, 0] - x) < 0.05, 1:].mean(axis=0)
                    for row in stack
                    if (abs(row[:, 0] - x) < 0.05).any()
                ]
            )
        )
    m = np.array([np.mean(p, axis=0) for p in per])
    err = np.array([np.std(p[:, 0], ddof=1) / np.sqrt(len(p)) for p in per])
    ax.errorbar(
        centers * 60,
        m[:, 0],
        err,
        fmt="o",
        ms=3.9,
        color=INK,
        capsize=2,
        lw=1,
        label="Late 2024",
    )
    ax.plot(centers * 60, m[:, 1], color=TEAL, lw=2.5, label="Changing width")
    ax.plot(centers * 60, m[:, 2], "--", color=RED, lw=1.8, label="Early width")
    ax.set(
        xlabel="Minutes from measured centre",
        ylabel="Change in light (parts per thousand)",
        ylim=(-25, 4.8),
        xlim=(-90, 90),
    )
    ax.legend(loc="lower left", borderpad=0.2, handlelength=1.7)


def cartoon(ax, z, grid):
    heading(ax, "A", "The stars overlap less as the orbit tips")
    ax.set(xlim=(-1.96, 6.35), ylim=(-1.89, 1.89))
    ax.set_axis_off()
    ax.set_aspect("equal", adjustable="box", anchor="N")
    r = z["orb5731312"]
    for t, x, year, h in [(58710, -0.4, "2019", 0), (60530, 3.6, "Late 2024", -1)]:
        b = np.median(r[(r[:, 1] == 0) & (abs(r[:, 0] - t) < 40), 2])
        ax.add_patch(Circle((x, 0), 1, color="#edb352"))
        ratio = 0.0277 / 0.0399
        d = (1 + ratio) * b
        ax.add_patch(Circle((x + d, 0), ratio, color="#354862"))
        ax.text(x + 0.48, 1.31, year, ha="center", weight="bold", fontsize=12)
        ax.text(
            x + 0.48,
            -1.36,
            f"{grid[h,0,1]/10:.1f}% of light lost",
            ha="center",
            fontsize=11,
        )
    ax.text(
        0.5,
        -0.02,
        "Model silhouettes at mid-eclipse  •  measured TESS depths",
        transform=ax.transAxes,
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def width(ax, grid, err, models, fits):
    heading(ax, "C", "Duration changes more than a fixed tilt allows")
    t = np.array([np.mean([f[1] for f in fits if f[0] in g]) for g in GROUPS])
    x = 2000 + (t - 51545) / 365.25
    ax.plot(x, models[0, 2:] * 60, "-", color=TEAL, label="Three-body model", lw=2.25)
    ax.plot(
        x,
        models[2, 2:] * 60,
        "--",
        color=RED,
        label="Fixed tilt, moving apsides",
        lw=1.8,
    )
    ax.errorbar(
        x,
        grid[:, 0, 0] * 60,
        err[:, 0] * 60,
        capsize=3,
        color=INK,
        fmt="o",
        ms=5,
        label="TESS",
    )
    ax.set(
        xlabel="Year", ylabel="Minutes at half depth", ylim=(42, 82), xlim=(2019, 2025)
    )
    ax.set_xticks(np.arange(2019, 2026))
    ax.ticklabel_format(useOffset=False)
    ax.legend(loc="lower left")


def orbit(ax, z):
    heading(ax, "D", "Gaia traces the known outer orbit")
    a = z["a5731312"]
    xx = sky.shape(a, TARGET, -1)
    _, b, res = sky.fit(a, [xx])
    pred = xx @ b[-2:]
    ax.plot(
        [-1.1, 1.1],
        [-1.1, 1.1],
        color=TEAL,
        lw=2,
        label="Predicted shape, fitted angle and size",
    )
    ax.axhline(0, color=RED, ls="--", lw=1.5, label="No orbit")
    ax.errorbar(
        pred,
        pred + res,
        yerr=np.hypot(a[:, 5], 0.10),
        fmt="o",
        ms=3,
        color=INK,
        alpha=0.76,
        ecolor="#8b9caa",
        lw=0.75,
    )
    ax.set(
        xlabel="Predicted along-scan motion (mas)",
        ylabel="Measured after nuisance fit (mas)",
        xlim=(-1.05, 1.05),
        ylim=(-1.14, 1.16),
    )
    ax.legend(loc="upper left", handlelength=1.5)
    ax.text(
        0.98,
        0.035,
        "4/120 field stars beat the raw gain",
        ha="right",
        transform=ax.transAxes,
        fontsize=9,
        color=RED,
    )


def spectroscopy(ax, bx, z):
    heading(ax, "E", "Two sets of lines travel in opposite directions")
    a = z["star5731312"]
    x = z["vis_velocity"]
    d = unpack(z, 5731312)
    p = pairs(d)
    q, s, arms, jack = speedtest(a, x, p)
    q0 = q[s.argmax()]
    m = measure(z["ccf"], banks(d))[0]
    wide = abs(x[:, 0]) * (1 + 1 / 0.665) > 60
    v1 = a[:, 1] + m[:, 0] - x[:, 1]
    v2 = v1 + m[:, 1]
    h = np.linspace(-93, 30)
    gamma = covariance(a, x.sum(axis=1))[-1]
    for ratio, color, ls, name in [
        (q0, TEAL, "-", "Residual spectra"),
        (0.665, RED, "--", "2022 model"),
    ]:
        ax.plot(
            h,
            gamma - (h - gamma) / ratio,
            ls,
            color=color,
            lw=2,
            label=f"{name}  {ratio:.3f}",
        )
    ax.scatter(
        v1[wide],
        v2[wide],
        color=INK,
        s=26,
        edgecolor="white",
        linewidth=0.6,
        zorder=4,
        label="11 resolved visits",
    )
    ax.axhline(gamma, color=MUTED, lw=1, ls=":")
    ax.set(
        xlabel="Brighter star velocity (km/s)",
        ylabel="Fainter star velocity (km/s)",
        ylim=(-183, 32),
        xlim=(-95, 32),
    )
    ax.legend(loc="lower left")
    heading(bx, "F", "The fainter star appears heavier than expected")
    for i, (color, arm) in enumerate(zip(["#81a9b7", "#9a80aa", "#d3946d"], p)):
        y = speedtest(a, x, arm[None, :, :])[1]
        bx.plot(
            q,
            y,
            color=color,
            lw=1,
            label="Individual wavelength ranges" if i == 0 else None,
        )
    bx.plot(q, s, lw=2.7, color=TEAL, label="All three ranges")
    bx.axvline(0.665, color=RED, ls="--", lw=1.6)
    bx.axvspan(q0 - 0.04, q0 + 0.04, color=TEAL, alpha=0.09)
    bx.text(0.654, 0.183, "2022", ha="right", color=RED, fontsize=10, weight="bold")
    bx.text(0.87, 0.155, f"{q0:.2f} ± 0.04\nworking scale", color=TEAL, weight="bold")
    bx.set(
        xlabel="Mass ratio  •  fainter / brighter",
        ylabel="Mean correlation of line residuals",
        xlim=(0.42, 1.1),
        ylim=(-0.044, 0.207),
    )
    bx.legend(loc="lower left", fontsize=8, ncol=2, handlelength=1.3)


def draw():
    z = np.load(ROOT / "evidence.npz")
    rec, _ = events(z)
    base, ratio, fits = fixed_tests(rec)
    inj = []
    for s in sum(GROUPS, ()):
        d = z[f"blank{s}"]
        inj.append(
            trials(
                [(d[d[:, 2] == i, 0], d[d[:, 2] == i, 1], d[0, 3]) for i in range(28)],
                s,
            )
        )
    grid, err, *_ = budget(fits, np.concatenate(inj))
    models = np.array(physical_rival(rec, z["orb5731312"], err[:, 0]))
    fig, ax = plt.subplots(3, 2, figsize=(13.6, 13.5))
    fig.subplots_adjust(
        left=0.085, right=0.969, top=0.885, bottom=0.151, wspace=0.255, hspace=0.51
    )
    fig.text(
        0.055,
        0.963,
        "KIC 5731312   /   A shrinking eclipse and two moving stars",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.055,
        0.936,
        "Kepler set the clock. TESS tests the changing silhouette. Gaia and APOGEE test how the stars move.",
        fontsize=12,
        color=MUTED,
    )
    cartoon(ax[0, 0], z, grid)
    eclipse(ax[0, 1], rec, fits, base)
    width(ax[1, 0], grid, err, models, fits)
    orbit(ax[1, 1], z)
    spectroscopy(ax[2, 0], ax[2, 1], z)
    fig.text(
        0.055, 0.091, "Same four-system test   /   TESS", fontsize=11, weight="bold"
    )
    fig.text(
        0.055,
        0.067,
        "6964043   weak dips return     •     5653126   secondary narrows     •     5731312   primary narrows     •     8023317   primary stays near 4%",
        fontsize=10,
    )
    fig.text(
        0.055,
        0.036,
        "B   Scatter across eclipses / √N.     C   Window error scales.     D   Includes a 0.10 mas floor.     E–F   Same spectra, two methods. Shading is a sensitivity range.",
        color=MUTED,
        fontsize=9,
    )
    fig.savefig(ROOT / "eclipses.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    draw()
