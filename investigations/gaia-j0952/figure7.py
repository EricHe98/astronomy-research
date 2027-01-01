"""Draw Figure 7 from the archived LISA chart at its native resolution."""

from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.image import imread
from matplotlib.text import Annotation

NAVY, BLUE = "#12263d", "#2259bb"
FIGURES = Path(__file__).resolve().parent / "figures"


def main():
    fig = Figure(figsize=(9.4, 4.7), dpi=170, facecolor="white")
    panel = imread(FIGURES / "lisa_panel.png")
    if panel.shape[:2] != (652, 1598):
        raise ValueError("Expected the native 1598 × 652 LISA panel")
    # The leading 'J0651 (' overlaps the sensitivity curve. Keep it intact
    # and replace only the trailing text and part of the annotation shaft.
    # Pixel rows count from the top of the raster, figure pixels from below.
    panel[193:216, 387:785] = 1
    panel[216:219, 540:706] = 1  # descenders of the old comma and parenthesis
    fig.figimage(panel)
    fig.add_artist(
        Annotation(
            "confirmed binary, 12.75 min)", (387, 652 - 213), xycoords="figure pixels",
            fontsize=10.2, weight="bold", color=NAVY,
        )
    )
    # Keep the sensitivity callout at its original position on the raster.
    width, height = 1598, 1462  # original composite, in pixels
    fig.add_artist(
        Annotation(
            "Projected four-year LISA sensitivity",
            (0.41 * width, 0.25 * height), xytext=(0.18 * width, 0.16 * height),
            xycoords="figure pixels",
            fontsize=10.5, weight="bold", color=BLUE,
            arrowprops=dict(arrowstyle="->", lw=1.5, color=BLUE, shrinkB=4),
        )
    )
    fig.text(
        0.12, 0.86, "J0952 could emit gravitational waves\nat nearly the same frequency as J0651",
        fontsize=16, weight="bold", color=NAVY, linespacing=1.18,
    )
    fig.savefig(FIGURES / "fig7_lisa.png")


if __name__ == "__main__":
    with mpl.rc_context({"font.family": "DejaVu Sans"}):
        main()
