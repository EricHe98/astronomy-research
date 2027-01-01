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
    ax.text(0, 1.14, letter, transform=ax.transAxes, color=TEAL, weight="bold", size=13.5)
    ax.annotate(
        title, (0, 1.14), xycoords="axes fraction", xytext=(18, 0), textcoords="offset points",
        annotation_clip=False, color=NAVY, weight="bold", size=13.5,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color(EDGE)
    ax.tick_params(colors=GREY, labelsize=9.8, length=3, pad=4)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, lw=0.65)


def observations(ax, x, light, err, size):
    ax.set(ylim=(70, 116), yticks=np.arange(70, 111, 10), ylabel="Brightness (% of median)")
    return ax.errorbar(
        x, light, yerr=err, fmt="o", ms=size, mew=0.7, color=NAVY,
        ecolor="#778fa5", elinewidth=0.85, capsize=1.5, zorder=4, clip_on=False,
    )


def chronology(ax, rows, selected, light, err):
    style(ax, "A", "La Silla, 24 March 2010")
    start = mdates.date2num(verify.column(rows, "date").astype("datetime64[ms]"))
    duration = verify.column(rows, "dt") / verify.DAY
    mid = start + duration / 2
    shade = dict(facecolor=TEAL, alpha=0.24, lw=0)
    for left, width in zip(start[selected], duration[selected]):
        ax.axvspan(left, left + width, **shade)
    ax.axhline(100, color=EDGE, lw=1, ls="--")
    dots = observations(ax, mid, light, err, 3.9)
    ax.set(
        xlim=(mid[0] - 110 / verify.DAY, mid[-1] + 110 / verify.DAY),
        xlabel="Exposure midpoint (UTC)",
    )
    ax.xaxis.set_major_locator(mdates.MinuteLocator(byminute=range(0, 60, 10)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    ax.legend(
        [dots, Patch(**shade)],
        [f"{len(rows)} J0952 measurements", f"{selected.sum()} Gaia-selected exposures"],
        loc="center right", bbox_to_anchor=(1, 1.16), frameon=False, ncol=2,
        columnspacing=1.4, handlelength=1.5, handletextpad=0.6, borderaxespad=0,
    )
    ax.text(
        0.266, 0.217, "All eight faintest measurements fell\nwithin the ten predicted exposures.",
        transform=ax.transAxes, ha="center", va="center", fontsize=10.4, weight="bold",
        color=TEAL, linespacing=1.3,
    )


def folded(ax, phase, light, err, grid, nominal, averaged):
    style(ax, "B", "Gaia-only eclipse profile")
    ax.axvline(0, color=GREY, lw=1, ls=":")
    ax.plot(grid, nominal, color=BLUE, lw=2.1, label="Nominal")
    ax.plot(grid, averaged, color=TEAL, lw=1.9, ls="--", label="With timing uncertainty")
    observations(ax, phase, light, err, 3.2)
    ax.set(
        xlim=(grid[0], grid[-1]), xticks=[-180, -90, 0, 90, 180],
        xlabel="Seconds from predicted mid-eclipse",
    )
    ax.legend(
        loc="center left", bbox_to_anchor=(0, 1.06), frameon=False, ncol=2,
        columnspacing=1.4, handlelength=2, handletextpad=0.6, borderaxespad=0, borderpad=0,
    )


def histogram(ax, target, controls):
    style(ax, "C", "Comparison-star test")
    n = np.count_nonzero(controls >= target)
    ax.text(
        0, 1.06, f"{n} of {len(controls)} comparison stars reached J0952’s score.",
        transform=ax.transAxes, color=INK, va="center", size=9.8,
    )
    bins = np.arange(-2, 4.51, 0.25)
    counts, _, _ = ax.hist(controls, bins=bins, color=INK, edgecolor="white", lw=0.7)
    verify.check(counts.sum(), len(controls), 0)
    ax.axvline(target, color=TEAL, lw=2.3)
    ax.set(
        xlim=(bins[0], bins[-1]), ylim=(0, 40), xticks=range(-2, 5),
        xlabel="Eclipse scale / adopted uncertainty", ylabel="Number of stars",
    )
    ax.text(
        target - 0.18, 37.8, f"J0952\n{target:.2f}", color=TEAL, weight="bold",
        ha="right", va="top", fontsize=11.5,
    )
    last = counts[np.flatnonzero(counts)[-1]]
    ax.annotate(
        f"Highest control\n{controls.max():.2f}", (controls.max(), last), xytext=(1.2, 13.4),
        color=INK, size=9.8, weight="bold", ha="left",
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
    for i in np.flatnonzero(np.isin(ids, [46, 50])):
        print(f"Exposure {ids[i]}: {phase[i]:+.3f} s, {light[i]:.3f}%")
    print(
        f"J0952 {target:.5f} • highest control {controls.max():.5f} • "
        f"{sum(controls >= target)}/{len(controls)} at least as high"
    )

    fig = Figure(figsize=(9.4, 7.9), dpi=200, facecolor="white")
    chronology(fig.add_axes([0.093, 0.574, 0.878, 0.33]), rows, selected, light, err)
    folded(fig.add_axes([0.093, 0.095, 0.385, 0.30]), phase, light, err, grid, nominal, averaged)
    histogram(fig.add_axes([0.586, 0.095, 0.385, 0.30]), target, controls)
    fig.savefig(OUTPUT)


if __name__ == "__main__":
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "axes.labelsize": 10.7,
            "axes.labelcolor": INK,
            "axes.labelpad": 6,
            "legend.fontsize": 9.8,
            "legend.labelcolor": INK,
            "timezone": "UTC",
        }
    ):
        main()
