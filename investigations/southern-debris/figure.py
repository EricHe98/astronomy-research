"""Figure from the committed tables, so a clean checkout can redraw it.

Gaia BP isn't plotted at all. Fourteen readings sit more than 0.6 mag
brighter than baseline, the wildest at -6.24 mag, so any honest axis
would hide the fades. Every BP point stays in lightcurves.csv.
"""
import json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = os.path.dirname(os.path.abspath(__file__))
lc = pd.read_csv(f"{H}/lightcurves.csv", dtype={"source_id": str})
de = pd.read_csv(f"{H}/decam.csv", dtype={"source_id": str})
follow = json.load(open(f"{H}/followup.json"))
leads = [("6497287883844626688", "WD J2352-5459 (XP DZ)", (58150, 58450), (0.9, -0.6)),
         ("5411745104625657344", "WD J0954-4540 (DA)", (58250, 58800), (1.05, -0.6)),
         ("5266565932888683904", "WD J0646-7107 (DA)", (57650, 58050), (1.9, -0.6))]
fig, grid = plt.subplots(3, 2, figsize=(14, 11.5), gridspec_kw=dict(width_ratios=[1.6, 1]))
styles = {"GaiaG": ("o", "#1f4e79", "Gaia G"), "SkyMapper_g": ("D", "#D55E00", "SkyMapper g"),
          "SkyMapper_r": ("^", "#E69F00", "SkyMapper r"),
          "SkyMapper_i": ("v", "#CC79A7", "SkyMapper i")}
for row, (sid, name, zoom, lim) in zip(grid, leads):
    q = lc[lc.source_id == sid]
    e = de[(de.source_id == sid) & (de.qc == "pass") & de.dm.notna()]
    for ax in row:
        for survey, (marker, color, label) in styles.items():
            z = q[q.survey == survey]
            if len(z):
                ax.errorbar(z.mjd, z.dm, yerr=z.err, fmt=marker, ms=4, alpha=.8,
                            color=color, ecolor=color, label=label)
        good, open_ = e[e.cal_err <= .10], e[e.cal_err > .10]
        ax.errorbar(good.mjd, good.dm, yerr=good.cal_err, fmt="*", ms=11,
                    color="#009E73", ecolor="#009E73", label="DECam forced")
        if len(open_):
            ax.errorbar(open_.mjd, open_.dm, yerr=open_.cal_err, fmt="*", ms=9,
                        mfc="none", color="#009E73", ecolor="#009E73",
                        label="DECam, cal err>0.10")
        ax.axhline(0, color="0.3", lw=.8); ax.grid(alpha=.2)
        ax.set_xlabel("MJD"); ax.set_ylim(*lim)
    row[0].set_xlim(56500, 59700); row[0].set_title(name, loc="left")
    row[0].set_ylabel("mag fainter than baseline")
    row[1].set_xlim(*zoom); row[1].set_title("event", fontsize=9)
    row[1].axvspan(zoom[0] + 20, zoom[0] + 20 + 1 / 24, color="0.5")
    row[1].plot([zoom[0] + 20] * 2, [0, .8], color="0.5", lw=3,
                label="1-hr eclipse, to scale")
grid[0][0].legend(ncol=2, fontsize=8, loc="lower left")
handles, labels = grid[0][1].get_legend_handles_labels()
grid[0][1].legend([h for h, l in zip(handles, labels) if "eclipse" in l],
                  [l for l in labels if "eclipse" in l], fontsize=7, loc="lower left")
# X-ray limits against the measured nearby CVs, in the spare corner.
ax = fig.add_axes([0.40, 0.035, 0.52, 0.075])
cvs = np.array([5.02,1.15,.18,6.75,1.32,1.08,2.66,1.21,.34,.17,.47,5.83,21.87,.14,
                16.22,1.51,.71,20.66,.34,1.97,.29,2.26,.84]) * 1e30
ax.scatter(cvs, np.zeros(len(cvs)), s=18, color="0.5", label="Rodriguez CVs")
for j, name in enumerate(("J2352", "J0954", "J0646")):
    limit = follow["erass"]["targets"][name]["bands"]["soft_0.2_2.3keV"]["luminosity_limit"]
    ax.errorbar([limit], [j + 1], xerr=[[limit * .8], [0]], fmt="none",
                color="#1f4e79", xuplims=True, capsize=4, elinewidth=1.4)
    ax.plot([limit], [j + 1], marker="<", ms=7, color="#1f4e79")
    ax.text(limit, j + 1.18, name, fontsize=7)
ax.set_title("eROSITA 99.87% soft limits vs Rodriguez CVs", fontsize=9, loc="left")
ax.set_xscale("log"); ax.set_yticks([]); ax.set_xlabel("soft X-ray luminosity (erg/s)", fontsize=8)
ax.tick_params(labelsize=7); ax.grid(alpha=.2); ax.legend(fontsize=7, loc="upper right"); ax.set_ylim(-0.6, 3.7)
fig.tight_layout(rect=[0, .15, 1, 1]); fig.savefig(f"{H}/debris.png", dpi=200)
print("debris.png")
