"""Visualize the fitted orbit examples and the geometric limit on the last visit."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent / "evidence"
COLORS = {"inside":"#b65224", "outside":"#126887"}


def main():
    records = json.loads((OUT / "orbit_compatibility.json").read_text())["tracks"]
    obs = pd.read_csv(OUT / "nmsr08_f158_positions.csv")
    plt.rcParams.update({"font.size":10, "font.family":"DejaVu Sans", "text.color":"#142e3e",
                         "axes.labelcolor":"#142e3e","xtick.color":"#365162","ytick.color":"#365162",
                         "axes.spines.right":False, "axes.spines.top":False,
                         "axes.edgecolor":"#a6b9bf","axes.titleweight":"bold"})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.65), gridspec_kw={"width_ratios":[1.22,1]})
    fig.subplots_adjust(bottom=.23, top=.81, left=.098, right=.975, wspace=.32)
    ax.set_title("Two example orbits fit each short track",loc="left",pad=18)
    ax.axvline(30,color="#63737e",linestyle="--",lw=1, zorder=0)
    ax.text(31.5, 2.48, "30 au", color="#63737e", fontsize=9)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#dee8ec",lw=.7)
    names = ["NMSR06","NMSR07","NMSR08"]
    for i, name in enumerate(names):
        for kind, dy in [("inside",.115),("outside",-.115)]:
            e = records[name]["solutions"][kind]
            y = 2-i+dy
            color = COLORS[kind]
            ax.plot([e["q_au"],e["Q_au"]],[y,y],lw=4,color=color,solid_capstyle="round")
            ax.scatter(e["r_au"],y,s=62,facecolor=color,edgecolor="white",lw=1.1,zorder=3)
    ax.set_yticks([2,1,0],names)
    ax.set_xlim(0,110)
    ax.set_ylim(-.5,2.65)
    ax.set_xlabel("Distance from the Sun (au)",labelpad=8)
    ax.legend(handles=[Line2D([0],[0],color=c,lw=3,label=n) for c,n in
                       [(COLORS["inside"],"Inner example"),(COLORS["outside"],"Outer example")]],
              loc="upper right",frameon=False,fontsize=9)
    bx.set_title("NMSR08 leaves the detector",loc="left",pad=18)
    bx.axhspan(-19,0,color="#e7edf1")
    bx.axhspan(0,5,color="#f6f0df")
    bx.axhline(0,color="#63737e",lw=.9)
    bx.axhline(5,color="#a68c50",lw=.9,ls="--")
    bx.text(47,1.2,"Within 5 pixels of edge",ha="right",fontsize=9,color="#745b27")
    bx.text(3,-14,"Outside WFI09",color="#536d79",fontsize=9)
    for k in COLORS:
        bx.plot(np.arange(1,len(obs)+1),obs[k+"_x"],color=COLORS[k],lw=1.45,marker=".",ms=4)
    bx.set(xlim=(.5,48.5),ylim=(-18,15),xticks=[1,12,24,36,48])
    bx.set_xlabel("F158 exposure in time order",labelpad=8)
    bx.set_ylabel("Predicted horizontal position (pixels)")
    fig.text(.02,.043,"Left: lines span closest to farthest distance on each fitted ellipse. Dots mark the observing epoch. "
             "Right: only the first 12 exposures give both paths a 5-pixel margin.",fontsize=9,color="#405b69")
    fig.savefig(OUT / "orbit_examples.png",dpi=165,facecolor="white")


if __name__ == "__main__":
    main()
