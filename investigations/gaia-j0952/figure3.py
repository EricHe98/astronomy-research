"""Draw Figure 3 from the frozen Gaia prediction and archived La Silla photometry."""

import json
from hashlib import sha256

import matplotlib as mpl
import matplotlib.dates as mdates
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Patch

import verify

NAVY, INK, GREY = "#12263d", "#19334b", "#51677c"
BLUE, TEAL = "#2259bb", "#007c73"
GRID, EDGE = "#dfe7ed", "#8da0b0"
OUTPUT = verify.HERE / "figures" / "fig3_rats_2010.png"


def prediction(rows, frozen):
    """Select frames using only their barycentric times, durations and Gaia."""
    t, dt = (verify.column(rows, key) for key in ("t", "dt"))
    phase, cycle = verify.phase(t, frozen["epoch"])
    blur = verify.forecast_error(t, frozen)
    a = frozen["gauss"]
    depth = a[3] / (1 - a[5])  # Fraction of the uneclipsed flux, as in validate.fraction.

    def loss(offset, timing_error=0.0):
        return depth * verify.profile(offset, dt, a[6], timing_error)

    pred = loss(phase, blur)
    verify.check(phase, verify.column(rows, "phase"), 1e-5)
    verify.check(cycle, verify.column(rows, "cycle"), 0)
    verify.check(pred, verify.column(rows, "pred"))

    # At each phase average over the actual shutter durations. Neither
    # curve uses a baseline, lag or depth estimated from the WFI fluxes.
    half = frozen["epoch"][1] / 2
    grid = np.linspace(-half, half, 1001)
    nominal = 100 * (1 - loss(grid[:, None]).mean(axis=1))
    averaged = 100 * (1 - loss(grid[:, None], blur).mean(axis=1))
    return phase, pred > 0.08, grid, nominal, averaged


def responses(record):
    """Apply the same adopted-error rule to J0952 and every comparison star."""
    fits = [record["main"], *record["control"]]
    scale, white, rescale, jack = (
        verify.column(fits, key) for key in ("scale", "white", "rescale", "jack")
    )
    se = np.maximum.reduce([white, white * rescale, jack])
    verify.check(se, verify.column(fits, "se"))
    control = scale[1:]
    floor = max(control.std(ddof=1), 1.4826 * np.median(abs(control - np.median(control))))
    verify.check(floor, record["floor"])
    adopted = np.maximum(se, floor)
    verify.check(adopted[0], record["adopted_se"])
    target, controls = record["z"], verify.column(record["control"], "z")
    verify.check(scale / adopted, np.r_[target, controls])
    verify.check(len(controls), record["n"], 0)
    verify.check(np.count_nonzero(controls >= target), record["exceed"], 0)
    return target, controls


def style(ax, letter, title):
    # Align the headings independently of the space needed for each legend.
    fig = ax.figure
    x, y = ax.get_position().x0, 0.90 if letter == "A" else 0.468
    fig.text(x, y, letter, color=TEAL, weight="bold", size=13, va="top")
    fig.text(x + 0.027, y, title, color=NAVY, weight="bold", size=13, va="top")
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color(EDGE)
    ax.tick_params(colors=GREY, labelsize=10, length=3, pad=4)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, lw=0.65)


def observations(ax, x, light, err, size):
    ax.set(ylim=(70, 116), yticks=np.arange(70, 111, 10), ylabel="Brightness (% of median)")
    return ax.errorbar(
        x, light, yerr=err, fmt="o", ms=size, mew=0.7, color=NAVY,
        ecolor="#778fa5", elinewidth=0.85, capsize=1.5, zorder=4, clip_on=False,
    )


def chronology(ax, rows, selected, light, err):
    style(ax, "A", "All eight faintest measurements fall within ten predicted eclipse windows")
    start = mdates.date2num(verify.column(rows, "date").astype("datetime64[ms]"))
    duration = verify.column(rows, "dt") / verify.DAY
    mid = start + duration / 2
    shade = dict(facecolor=TEAL, alpha=0.42, lw=0)
    for left, width in zip(start[selected], duration[selected]):
        ax.axvspan(left, left + width, **shade)
    ax.axhline(100, color=EDGE, lw=1, ls="--")
    dots = observations(ax, mid, light, err, 3.9)
    ax.set(
        xlim=(mid[0] - 110 / verify.DAY, mid[-1] + 110 / verify.DAY),
        xlabel="Exposure midpoint on 24 March 2010 (UTC)",
    )
    ax.xaxis.set_major_locator(mdates.MinuteLocator(byminute=range(0, 60, 10)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    ax.legend(
        [dots, Patch(**shade)],
        ["Observed brightness", "Predicted eclipse exposures"],
        loc="lower left", bbox_to_anchor=(0, 1.04), frameon=False, ncol=2,
        columnspacing=1.6, handlelength=1.5, handletextpad=0.6, borderaxespad=0, borderpad=0,
    )


def folded(ax, phase, light, err, grid, nominal, averaged):
    style(ax, "B", "The eclipse matches the\npredicted timing and depth")
    ax.axvline(0, color=GREY, lw=1, ls=":")
    (model,) = ax.plot(grid, nominal, color=BLUE, lw=2.2)
    (blurred,) = ax.plot(grid, averaged, color=TEAL, lw=2, ls="--")
    dots = observations(ax, phase, light, err, 3.3)
    ax.set(
        xlim=(grid[0], grid[-1]), xticks=[-180, -90, 0, 90, 180],
        ylim=(60, 116), xlabel="Seconds from predicted mid-eclipse",
    )
    legend = dict(
        loc="lower left", frameon=False, handlelength=1.6, handletextpad=0.5,
        borderaxespad=0, borderpad=0,
    )
    first = ax.legend(
        [dots, model], ["La Silla observations", "Gaia prediction"],
        bbox_to_anchor=(0, 1.115), ncol=2, columnspacing=1.1, **legend,
    )
    ax.add_artist(first)
    ax.legend([blurred], ["Timing-averaged prediction"], bbox_to_anchor=(0, 1.035), **legend)
    # Compare a centered exposure with the faintest observation. The two
    # normalizations (uneclipsed flux and observed median) are independent.
    ax.annotate(
        f"Predicted maximum dimming: ~{100 - nominal.min():.0f}%\n"
        f"Observed maximum dimming: {100 - light.min():.1f}%",
        xy=(0, nominal.min()), xytext=(0, 64.8), ha="center", va="center",
        weight="bold", size=10.2, color=NAVY, linespacing=1.28,
        bbox=dict(facecolor="white", edgecolor="none", pad=2),
        arrowprops=dict(arrowstyle="->", lw=1.4, color=BLUE, shrinkB=11),
    )


def histogram(ax, target, controls):
    verify.check(np.count_nonzero(controls >= target), 0, 0)
    style(ax, "C", f"None of {len(controls)} comparison stars\nshowed as strong a signal")
    bins = np.arange(-2, 4.51, 0.25)
    counts, _, _ = ax.hist(controls, bins=bins, color=INK, edgecolor="white", lw=0.7)
    verify.check(counts.sum(), len(controls), 0)
    ax.axvline(target, color=TEAL, lw=2.3)
    ax.set(
        xlim=(bins[0], bins[-1]), ylim=(0, 40), xticks=range(-2, 5),
        xlabel="Standardized eclipse signal", ylabel="Number of comparison stars",
    )
    ax.text(
        target - 0.18, 37.8, f"J0952\n{target:.2f}", color=TEAL, weight="bold",
        ha="right", va="top", fontsize=12.5, backgroundcolor="white",
    )
    last = counts[np.flatnonzero(counts)[-1]]
    ax.annotate(
        f"Highest control\n{controls.max():.2f}", (controls.max(), last), xytext=(1.2, 14),
        color=INK, size=10.5, weight="bold", ha="left", backgroundcolor="white",
        arrowprops=dict(arrowstyle="->", color=INK, lw=1.2, shrinkB=3),
    )


def main():
    blob = (verify.HERE / "prediction.json").read_bytes()
    if sha256(blob).hexdigest() != verify.FROZEN:
        raise ValueError("The frozen Gaia prediction has changed")
    data = json.loads((verify.HERE / "evidence.json").read_bytes())
    record = data["rats"]["photometry"]["sky_primary"]
    rows = record["table"]
    if len(rows) != 80 or not all(row["keep"] for row in rows):
        raise ValueError("Expected the 80 accepted WFI exposures")
    ids = verify.column(rows, "i")
    verify.check(ids, np.arange(1, 81), 0)
    phase, selected, grid, nominal, averaged = prediction(rows, json.loads(blob))
    verify.check(selected, verify.column(data["figure"]["rats"], "highlight"), 0)
    light, err = (100 * verify.column(rows, key) for key in ("relative", "err"))
    faintest = light.argsort()[:8]
    verify.check(selected.sum(), 10, 0)
    verify.check(selected[faintest].sum(), 8, 0)
    target, controls = responses(record)
    print("Selected exposures", ids[selected], "• eight faintest", ids[faintest])
    print(
        f"Below 90% among selections: {sum(light[selected] < 90)} • "
        f"mean selected {light[selected].mean():.3f}%, remaining {light[~selected].mean():.3f}%"
    )
    print(f"Peak Gaia dimming after exposure averaging: {100 - nominal.min():.4f}%")
    for i in faintest[:2]:
        print(
            f"Exposure {ids[i]}: {phase[i]:+.4f} s, "
            f"dimming {100 - light[i]:.4f}% ± {err[i]:.3f} percentage points"
        )
    print(
        f"J0952 {target:.5f} • highest control {controls.max():.5f} • "
        f"{sum(controls >= target)}/{len(controls)} at least as high"
    )

    fig = Figure(figsize=(9.4, 9.4), dpi=200, facecolor="white")
    fig.text(
        0.089, 0.974, "Gaia successfully predicts eclipses recorded in 2010",
        size=19, color=NAVY, weight="bold", va="top",
    )
    chronology(fig.add_axes([0.089, 0.569, 0.881, 0.266]), rows, selected, light, err)
    folded(fig.add_axes([0.089, 0.076, 0.401, 0.278]), phase, light, err, grid, nominal, averaged)
    histogram(fig.add_axes([0.60, 0.076, 0.37, 0.32]), target, controls)
    fig.savefig(OUTPUT)


if __name__ == "__main__":
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "axes.labelsize": 10.7,
            "axes.labelcolor": INK,
            "axes.labelpad": 6,
            "legend.fontsize": 10.1,
            "legend.labelcolor": INK,
            "timezone": "UTC",
        }
    ):
        main()
