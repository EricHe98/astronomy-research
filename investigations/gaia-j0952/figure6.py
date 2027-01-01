"""Redraw the Gaia-only timing test in Figure 6 from the offline evidence."""

import json
from hashlib import sha256

import matplotlib as mpl
import matplotlib.dates as mdates
import numpy as np
from matplotlib.figure import Figure
from matplotlib.image import imread
from matplotlib.text import Annotation

import verify

NAVY, INK, GREY = "#12263d", "#19334b", "#51677c"
BLUE, OCHRE, TEAL = "#2259bb", "#a45b1e", "#007c73"
FIGURES = verify.HERE / "figures"
ORIGIN = mdates.date2num(np.datetime64("2020-05-31"))  # JD 2459000.5 TDB


def prediction(k, epoch):
    """O−C at assigned cycles, relative to the tangent E + kP, in seconds."""
    e, p, dp = epoch
    reference = e + np.asarray(k) * p
    t = reference.copy()
    # As in rivals.py, invert the cubic phase in clock.distances without
    # rounding to a nearby cycle. By 2010 the shift exceeds a whole interval.
    for _ in range(3):
        x = (t - e) / p
        t -= p * (x * (1 + x * dp * (-0.5 + x * dp * 11 / 18)) - k)
    return t - reference


def timing(ax, frozen, data):
    epoch = frozen["epoch"]
    e, p, _ = epoch
    k, oc, sigma, line, _ = verify.centers(data, frozen)
    # centers() sorts by time. The archived asymmetric bars follow visit order.
    order = np.argsort(verify.column(data["centres"], "k"))
    errors = np.asarray(data["figure"]["timing"]["error_s"])[order].T

    def date(cycles, offset):
        return ORIGIN + (e + cycles * p + offset) / verify.DAY

    def linear(cycles):
        return np.polynomial.polynomial.polyval(cycles / 1e5, line)

    def rms(model):
        return np.sqrt(np.average((oc - model) ** 2, weights=sigma**-2))

    model_rms, line_rms = rms(prediction(k, epoch)), rms(linear(k))
    print(f"14 Gaia midpoints • weighted RMS (s) brightness {model_rms:.6f}, linear {line_rms:.6f}")

    # The single La Silla epoch enters only as a test of the two Gaia models.
    event = data["rats"]["checks"]["fit"]
    j, observed = event["k"], event["oc"]
    error = event["absolute_clock"]["5.0"]["error"]
    expected = prediction(j, epoch)
    uncertainty = verify.forecast_error(np.array([e + j * p + expected]), frozen)[0]
    lag = observed - expected
    verify.check(lag, data["rats"]["photometry"]["sky_primary"]["phase_fit"]["lag"], 1e-4)
    cycles = np.r_[j, k]
    phase, assigned = verify.phase(e + cycles * p + prediction(cycles, epoch), epoch)
    verify.check(assigned, cycles, 0)
    verify.check(phase, 0, 1e-6)
    print(
        f"La Silla k={j} • O−C (s) observed {observed:.6f}, predicted {expected:.6f}, "
        f"lag {lag:+.6f}, prediction uncertainty {uncertainty:.3f}"
    )

    grid = np.linspace(j - 12000, k[-1] + 12000, 800)
    curve = prediction(grid, epoch)
    spread = verify.forecast_error(e + grid * p + curve, frozen)
    x = date(grid, curve)
    band = ax.fill_between(x, curve - spread, curve + spread, color=BLUE, alpha=0.19, lw=0)
    ax.plot(date(grid, linear(grid)), linear(grid), "--", lw=2.2, color=OCHRE)
    ax.plot(x, curve, lw=2.6, color=BLUE)

    # These uncertainties are smaller than the markers at this scale.
    def points(x, y, err, marker, size, color):
        (dots,) = ax.plot(x, y, marker, ms=size, color=color, zorder=3)
        ax.errorbar(
            x, y, yerr=err, fmt="none", color="white", capsize=1.6,
            capthick=0.65, elinewidth=0.7, zorder=4,
        )
        return dots

    gaia = points(date(k, oc), oc, errors, "o", 6.6, NAVY)
    ground = date(j, observed)
    points(ground, observed, error, "D", 8.6, TEAL)

    def label(text, xy, position, color, gap=3):
        ax.annotate(
            text, xy, xytext=position, textcoords="axes fraction", color=color,
            fontsize=10.4, weight="bold", va="center", linespacing=1.21,
            arrowprops=dict(arrowstyle="->", lw=1.5, color=color, shrinkB=gap),
        )

    label(
        f"Constant eclipse interval\nGaia midpoint fit · {line_rms:.2f} s weighted RMS",
        (date(-390000, linear(-390000)), linear(-390000)), (0.03, 0.915), OCHRE,
    )
    target = prediction(-33000, epoch)
    label(
        f"Decreasing eclipse interval\nGaia brightness fit · {model_rms:.2f} s weighted RMS",
        (date(-33000, target), target), (0.515, 0.915), BLUE,
    )
    direction = "earlier" if lag < 0 else "later"
    label(
        f"2010 La Silla observation\n{abs(lag):.1f} s {direction} than the Gaia-only prediction",
        (ground, observed), (0.255, 0.125), TEAL, gap=10,
    )
    ax.legend(
        [gaia, band],
        ["14 Gaia eclipse midpoints", f"Gaia prediction (±1σ, {uncertainty:.1f} s in 2010)"],
        loc="center left", bbox_to_anchor=(0.53, 0.46), fontsize=10.6, labelcolor=INK,
        framealpha=1, edgecolor="none", labelspacing=0.7, handlelength=1.6,
    )

    ax.set(
        xlim=mdates.datestr2num(["2009-09-13", "2020-03-14"]), ylim=(-515, 120),
        xlabel="Year", ylabel="Observed − calculated\neclipse time (seconds)",
    )
    ax.xaxis.set_major_locator(mdates.YearLocator(2))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dfe7ed", lw=0.7)
    ax.tick_params(colors=GREY, labelsize=10.5, pad=6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#8da0b0")


def main():
    blob = (verify.HERE / "prediction.json").read_bytes()
    if sha256(blob).hexdigest() != verify.FROZEN:
        raise ValueError("The frozen Gaia prediction has changed")
    data = json.loads((verify.HERE / "evidence.json").read_bytes())
    fig = Figure(figsize=(9.4, 8.6), dpi=170, facecolor="white")
    ax = fig.add_axes([0.12, 0.57, 0.85, 0.36])
    timing(ax, json.loads(blob), data)

    # Keep the original sensitivity curve and all three strain markers at 1:1.
    fig.figimage(imread(FIGURES / "fig6_lisa.png"))
    fig.add_artist(
        Annotation(
            "Projected four-year LISA sensitivity",
            (0.41, 0.25), xytext=(0.18, 0.16), xycoords="figure fraction",
            fontsize=10.5, weight="bold", color=BLUE,
            arrowprops=dict(arrowstyle="->", lw=1.5, color=BLUE, shrinkB=4),
        )
    )
    for y, title in [
        (0.946, "Testing the Gaia-only eclipse prediction at La Silla"),
        (0.457, "Gravitational-wave frequency and estimated strain"),
    ]:
        fig.text(0.12, y, title, fontsize=14.2, weight="bold", color=NAVY)
    fig.savefig(FIGURES / "fig6_timing_lisa.png", dpi=170)


if __name__ == "__main__":
    with mpl.rc_context(
        {"font.family": "DejaVu Sans", "axes.labelsize": 11, "axes.labelcolor": INK}
    ):
        main()
