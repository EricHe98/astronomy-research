"""Redraw the follow-up from the reduced evidence. No archive or job submissions."""

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path

import independent as alt
import supernova as sn

INK = "#162D46"
TEAL = "#007870"
RED = "#B53E29"
PLUM = "#775399"
GRAY = "#566B81"
PAPER = "#FAFBFD"
BANDS = ["#18756B", "#D05F2F", "#71519B"]


def draw(path, table, ys, pieces, images, scores, spectra, history, wing):
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": "#B8C4CE",
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "legend.frameon": False,
            "legend.fontsize": 9.2,
            "axes.titleweight": "bold",
            "axes.titlesize": 13,
            "figure.facecolor": PAPER,
        }
    ):
        fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(14.6, 9.4))
        fig.subplots_adjust(
            top=0.805, bottom=0.106, left=0.070, right=0.975, wspace=0.215, hspace=0.54
        )
        fig.text(
            0.07,
            0.935,
            "Two likely explosions in a search for torn-apart stars",
            fontsize=22,
            weight="bold",
        )
        fig.text(
            0.07,
            0.895,
            "The colour and timing tests narrow the alternatives. No new tidal disruption is established.",
            fontsize=13,
            color=GRAY,
        )

        def caption(ax, title, note):
            ax.set_title(title, loc="left", pad=28)
            ax.text(0, 1.037, note, transform=ax.transAxes, fontsize=10, color=GRAY)
            ax.grid(axis="y", color="#D0DCE3", alpha=0.55, lw=0.6)
            ax.set_axisbelow(True)

        caption(
            a,
            "A   A Type Ia pattern predicts the red side",
            "Rank 2   /   One DESI spectrum, two separate wavelength intervals",
        )
        a.axvspan(3800, 6250, color="#E5F2FA", ec="none")
        a.axvspan(6350, 8350, color="#FCEBDE", ec="none")
        z = table[table["rank"] == 2]
        seq = [
            (z.index[5], RED, "Other supernova (Ic)"),
            (z.index[0], TEAL, "Type Ia (SN 2008C)"),
        ]
        j = 0
        for lo in sn.bands():
            sl = slice(j, j + len(lo))
            a.plot(
                sn.W[lo],
                ys[2][sl] * 100,
                color=INK,
                lw=1.6,
                label="DESI" if j == 0 else None,
                zorder=5,
            )
            for k, col, name in seq:
                a.plot(
                    sn.W[lo],
                    pieces[k][sl] * 100 * table.loc[k, "scale"],
                    color=col,
                    lw=1.9 if col == TEAL else 1.25,
                    ls="-" if col == TEAL else "--",
                    label=name if j == 0 else None,
                )
            j += len(lo)
        a.text(
            0.035,
            0.902,
            "FIT HERE",
            color="#23638D",
            weight="bold",
            transform=a.transAxes,
        )
        a.text(
            0.59,
            0.902,
            "PREDICT HERE",
            color="#974A2A",
            weight="bold",
            transform=a.transAxes,
        )
        a.set(
            xlim=(3760, 8400),
            xlabel="Observed wavelength (Å)",
            ylabel="Spectral contrast (%)",
        )
        mn, mx = a.get_ylim()
        a.set_ylim(mn - 0.22 * (mx - mn), mx + 0.12 * (mx - mn))
        hd, lb = a.get_legend_handles_labels()
        a.legend(
            [hd[i] for i in (0, 2, 1)],
            [lb[i] for i in (0, 2, 1)],
            loc="lower left",
            ncol=3,
            columnspacing=0.85,
        )

        caption(
            b,
            "B   The flash fades on a second telescope",
            "ZTF difference flux   /   Three points set the scale. The gap hides maximum.",
        )
        g = images.loc[(images["rank"] == 2) & ~images.repeat].sort_values("lag")
        # Plot model points only where a frame exists. There is no observation of peak.
        for col, band, mark in zip(BANDS, ("zg", "zr", "zi"), ("o", "s", "^")):
            use = g.band == band
            t = g[use]
            b.errorbar(
                t.lag,
                t.flux,
                t.se,
                marker=mark,
                ms=4.8,
                lw=1.1,
                color=col,
                ls="none",
                capsize=2,
                label=band[1],
            )
            # Offset only predicted points for readability.
            b.errorbar(
                t.lag + 0.78,
                t.predicted,
                t.norm_se,
                marker=mark,
                ms=4.6,
                color=col,
                mfc="white",
                lw=0.9,
                ls="none",
            )
        b.axvspan(-23.97, -1.1, ec="none", color="#EDF1F6")
        b.axvline(0, color=GRAY, lw=1, ls=":")
        b.axhline(0, color=GRAY, lw=0.7)
        b.text(-21.9, 64, "23-day gap", fontsize=9.5, color=GRAY)
        b.text(-7, 78, "DESI", color=GRAY, fontsize=9.5)
        handles, _ = b.get_legend_handles_labels()
        handles.append(
            Line2D(
                [], [], marker="o", mfc="white", mec=INK, ls="none", label="Ia forecast"
            )
        )
        b.legend(
            handles=handles,
            loc="upper right",
            ncol=4,
            columnspacing=0.65,
            handlelength=1,
        )
        b.set(
            xlabel="Days from the DESI spectrum",
            ylabel="Extra light (µJy)",
            ylim=(-22, 87),
            xlim=(-28, 68),
        )

        caption(
            c,
            "C   A second flare resembles a fading supernova",
            "Rank 8, Gaia21fum   /   Compare at each galaxy’s narrow-line redshift",
        )
        for i, z, col, name in [
            (18, 0.0346, TEAL, "Known SN 2021too"),
            (8, 0.0391, INK, "Gaia21fum"),
        ]:
            x, y, w = alt._clean(*spectra[i], z)
            f, wt = alt.bins(x, y, w)
            u = alt.OBS / (1 + z)
            sm = alt.smooth(wt, 2)
            p = alt.smooth(wt * f, 2) / np.maximum(sm, 1e-9)
            p[(sm < 0.01) | (u > 8850) | (u < 4000)] = np.nan
            c.plot(u, p * 100, lw=1.9 if i == 18 else 1.6, color=col, label=name)
        c.axvspan(7570 / 1.0391, 7710 / 1.0346, color="#F8D6BE", alpha=0.65, zorder=0)
        c.set(
            xlim=(3995, 9000),
            xlabel="Rest wavelength (Å)",
            ylabel="Masked, smoothed contrast (%)",
        )
        mn, mx = c.get_ylim()
        c.set_ylim(mn - 0.04 * (mx - mn), mx + 0.20 * (mx - mn))
        c.text(
            0.63, 0.897, "Earth’s O₂", transform=c.transAxes, color=RED, fontsize=9.5
        )
        c.legend(loc="upper left", ncol=1)
        caption(
            d,
            "D   The broad wings were there 19 years earlier",
            "Rank 283   /   Both shaded bands avoid the narrow hydrogen core",
        )
        x = np.arange(6105, 7000, 10)
        for left, right in ((6460, 6520), (6610, 6670)):
            d.axvspan(left, right, color="#DDECE9", ec="none")
        for h, col, style in zip(
            history[history["rank"] == 283].sort_values("lag").itertuples(),
            (PLUM, RED, INK),
            ("--", ":", "-"),
        ):
            f = wing[h.Index]
            l, r = [
                np.nanmedian(f[(x > start) & (x < end)])
                for start, end in [(6380, 6430), (6770, 6830)]
            ]
            norm = l + (x - 6405) * (r - l) / (6800 - 6405)
            d.plot(
                x,
                f / norm,
                label=("SDSS " if h.lag < -365 else "DESI ") + str(h.date),
                lw=1.65,
                color=col,
                ls=style,
            )
        d.axhline(1, color=GRAY, lw=0.8, ls="--")
        d.set(
            xlim=(6340, 6870),
            xlabel="Rest wavelength (Å)",
            ylabel="Flux / local continuum",
        )
        d.legend(loc="upper right")
        fig.text(
            0.07,
            0.025,
            "A, C, D show spectral profiles. In B, filled points show observations ±1 error scale. Open symbols show forecasts shifted 0.78 day right, with shared scale uncertainty only.",
            fontsize=10,
            color=GRAY,
        )
        fig.savefig(path, dpi=170)
        plt.close(fig)


if __name__ == "__main__":
    from verify import details

    details(
        Path(__file__).with_name("review.npz"),
        figure=Path(__file__).with_name("figure.png"),
    )
