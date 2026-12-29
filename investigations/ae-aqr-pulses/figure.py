"""Draw from individual FOS readings and the model in response.py."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Arc, FancyArrowPatch
import numpy as np
from pulse import timing, harmonics, fit, stats, jack, DAY, P
from response import years, pooled, design
from verify import data, HERE

INK = "#172E43"
TEAL = "#00766D"
UV = "#5444B1"
RED = "#BF502B"
GRAY = "#586C80"
GRID = "#DCE5EA"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": GRID,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "legend.frameon": False,
    }
)


def style(a, t, s):
    a.spines[["top", "right", "left"]].set_visible(False)
    a.tick_params(length=0, pad=6)
    a.grid(axis="y", color=GRID, linewidth=0.7)
    a.set_axisbelow(True)
    a.text(0, 1.15, t, fontsize=13.5, weight="bold", transform=a.transAxes)
    a.text(0, 1.052, s, fontsize=10, color=GRAY, transform=a.transAxes)


def flare(a, y):
    style(
        a,
        "A   The same flare in two colors",
        "21 October 1993  /  One Hubble pointing, 2.58 s sampling",
    )
    # Include the largest UV spike, not just a clean interval.
    v = y[y[:, 1] == 15]
    t = (v[:, 0] - v[0, 0]) * 1440
    for c, clr, label in [(2, UV, "Ultraviolet"), (-1, RED, "Broad band")]:
        a.plot(t, v[:, c] / np.mean(y[:, c]), lw=1, color=clr, label=label)
    a.set(
        xlim=(0, t.max()),
        xlabel="Minutes from start of exposure",
        ylabel="Flux / campaign mean",
    )
    a.legend(loc="upper left", ncol=2, fontsize=10, handlelength=1.3)
    a.set_ylim(0, 3.85)


def fold(a, y):
    style(
        a,
        "B   The pulse grows less than the flare",
        "1993 UV  /  Same flux scale in both brightness ranges",
    )
    t, g, b, X, r, v, z, scale, _, f, fo = design(y)
    # Phase from fixed clock. Remove local trends from data & model equally.
    ph = (timing(t) + 0.24) % 1
    fine = np.linspace(0, 1, 301)
    ps = harmonics(fine - 0.24)
    period = P * DAY
    a.axhline(0, color=GRAY, alpha=0.5, lw=0.8)
    for i, mask in enumerate([f <= np.median(f), f >= np.quantile(f, 0.9)]):
        h = np.unique(g[mask], return_inverse=True)[1]
        s = stats(X[mask, :4], r[mask], h)
        co = fit(s.sum(0))[0]
        clr = [TEAL, UV][i]
        curve = ps @ co
        if i == 0:
            quiet = curve
            level = f[mask].mean()
            jack0 = ps @ fit(s.sum(0) - s)[0].T
        else:
            factor = f[mask].mean() / level
            a.plot(
                fine * period,
                quiet * factor,
                ls="--",
                color=GRAY,
                label=f"Quiet × {factor:.2f}",
                lw=1.6,
            )
            err = jack(jack0.T) * factor
            a.fill_between(
                fine * period,
                quiet * factor - err,
                quiet * factor + err,
                color=GRAY,
                alpha=0.14,
                lw=0,
            )
        a.plot(
            fine * period, curve, lw=2, color=clr, label=["Lower half", "Top tenth"][i]
        )
        yb = r[mask] + (harmonics(ph[mask] - 0.24) - X[mask, :4]) @ co
        n = 14
        bx = np.floor(ph[mask] * n).astype(int)

        def means(m):
            return np.bincount(bx[m], yb[m], minlength=n) / np.bincount(
                bx[m], minlength=n
            )

        ye = jack(np.array([means(h != j) for j in np.unique(h)]))
        a.errorbar(
            (np.arange(n) + 0.5) * period / n,
            means(h >= 0),
            ye,
            fmt=["o", "s"][i],
            color=clr,
            ms=4,
            ecolor=clr,
            elinewidth=0.95,
            capsize=2,
        )
    a.set(
        xlim=(0, period),
        ylim=(-1.03, 1.65),
        xticks=[0, 8, 16, 24, 32],
        xlabel="Seconds into one white-dwarf rotation",
        ylabel="UV above local trend  (flux units)",
    )
    a.legend(
        loc="upper center", ncol=3, fontsize=9.7, columnspacing=1.2, handlelength=1.6
    )


def slopes(a, d):
    style(
        a,
        "C   How much extra light pulses?",
        "Per 100 extra units in each band  /  Equal weight per year",
    )
    a.axvline(0, color=GRAY, ls="--", lw=1.2)
    for j in [0, 1]:
        for k, c in enumerate([UV, RED]):
            idx = j + 2 * k
            y = 3 - j * 2 - k
            x = d["coef"][idx] * 100
            err = d["error"][idx] * 100
            a.errorbar(
                x,
                y,
                xerr=err,
                fmt=["o", "s"][k],
                color=c,
                capsize=4,
                ms=7,
                elinewidth=2,
            )
            a.text(
                x + err + 0.18,
                y,
                f"{x:+.2f} ± {err:.2f}",
                va="center",
                color=c,
                fontsize=10.5,
            )
            if k == 1:
                value = np.mean([r["coef"][j] for r in d["years"]]) * 100
                a.scatter(
                    value,
                    y,
                    marker="D",
                    s=43,
                    facecolor="white",
                    edgecolor=INK,
                    zorder=4,
                )
    a.set(
        yticks=[3, 2, 1, 0],
        yticklabels=["33 s   UV", "Broad", "16.5 s   UV", "Broad"],
        xlim=(-0.65, 5.1),
        ylim=(-0.98, 3.48),
        xlabel="Added pulse semiamplitude per 100 units of brightening",
    )
    a.scatter(-0.23, -0.74, marker="D", s=38, facecolor="white", edgecolor=INK)
    a.text(
        0.03,
        -0.74,
        "Broad prediction if added light pulses equally",
        fontsize=9.8,
        va="center",
    )


def contrast(a, d, y):
    style(
        a,
        "D   The stronger color difference repeats",
        "UV minus broad response  /  Zero means the same fraction",
    )
    a.axvline(0, ls="--", lw=1, color=GRAY)
    a.axhspan(0.5, 1.5, color="#EDF5F7", zorder=-2)
    for i, s in enumerate([*d["years"], d, pooled(y, within=True)]):
        for j, c in enumerate([INK, TEAL]):
            val = s["coef"][4 + j]
            err = s["error"][4 + j]
            if i == 2:
                err = max(err, s["restricted"][j])
            a.errorbar(
                100 * val,
                3 - i + 0.13 - 0.26 * j,
                xerr=100 * err,
                fmt=["o", "^"][j],
                ms=6,
                color=c,
                elinewidth=1.8,
                capsize=3,
                label=["33 seconds", "16.5 seconds"][j] if i == 0 else None,
            )
    a.set(
        yticks=[3, 2, 1, 0],
        yticklabels=["1992", "1993", "Both years", "Within pointings"],
        ylim=(-0.49, 4.07),
        xlim=(-0.52, 4.35),
        xlabel="Difference in percentage points",
    )
    a.legend(loc="upper center", ncol=2, fontsize=10)


def sketch(f):
    a = f.add_axes([0.806, 0.879, 0.17, 0.113])
    a.set(xlim=(0, 3.9), ylim=(0, 1.7), aspect="equal")
    a.axis("off")
    a.add_patch(Circle((2.94, 0.88), 0.57, facecolor="#E1E7F5", edgecolor=INK, lw=1.2))
    a.plot([2.7, 3.18], [0.11, 1.65], ls="--", color=INK, lw=1)
    a.add_patch(Ellipse((3.23, 1.12), 0.28, 0.18, angle=-44, color=UV))
    a.add_patch(Ellipse((2.63, 0.67), 0.25, 0.15, angle=-38, color=UV))
    a.add_patch(
        Arc(
            (2.94, 0.88),
            1.65,
            0.54,
            angle=-16,
            theta1=163,
            theta2=369,
            lw=1.25,
            color=INK,
        )
    )
    a.add_patch(
        FancyArrowPatch(
            (3.64, 0.55), (3.74, 0.7), arrowstyle="-|>", color=INK, mutation_scale=12
        )
    )
    a.text(2.02, 1.05, "Rotating dwarf", ha="right", size=10, weight="bold")
    a.text(2.02, 0.71, "Two bright regions", ha="right", size=9, color=UV)
    a.text(2.02, 0.37, "Illustration", ha="right", size=8, color=GRAY)


def main():
    _, y = data()
    d = pooled(y)
    late = years(y)[1]
    f, axes = plt.subplots(2, 2, figsize=(14, 9.6))
    f.subplots_adjust(
        left=0.085, right=0.969, bottom=0.135, top=0.807, hspace=0.65, wspace=0.37
    )
    f.text(
        0.049,
        0.95,
        "AE Aquarii   /   A pulse that grows more in ultraviolet light",
        fontsize=20,
        weight="bold",
    )
    f.text(
        0.05,
        0.91,
        "Probable at 33 seconds    •    Simultaneous Hubble measurements in 1992 and 1993    •    The heat source remains uncertain",
        fontsize=11,
        color=GRAY,
    )
    sketch(f)
    flare(axes[0, 0], late)
    fold(axes[0, 1], late)
    slopes(axes[1, 0], d)
    contrast(axes[1, 1], d, y)
    f.text(
        0.05,
        0.046,
        "HST / FOS   •   UV = selected 1250–2300 Å continuum in units of 10⁻¹⁴ erg s⁻¹ cm⁻² Å⁻¹.  Broad = undispersed light near 3400 Å.  Each read samples both bands.",
        fontsize=9.8,
        color=GRAY,
    )
    f.text(
        0.05,
        0.022,
        "Bars and shading use whole-sequence deletions. The combined contrast uses the larger of that error and null scatter. Within-pointing fits remove changes between exposures.",
        fontsize=9.8,
        color=GRAY,
    )
    f.savefig(HERE / "pulses.png", dpi=180, facecolor="white")
    plt.close(f)


if __name__ == "__main__":
    main()
