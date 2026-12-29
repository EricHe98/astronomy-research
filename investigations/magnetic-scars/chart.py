import numpy as np
from obtain import HERE
from signal2 import bands, control
from matplotlib import pyplot as plt


def draw(z, r, survey):
    a, b = control()
    p = r["P"]
    fig, ax = plt.subplots(
        4,
        2,
        figsize=(10, 9),
        layout="constrained",
        sharex=True,
        sharey="row",
        height_ratios=[1.45, 1, 1, 1],
    )
    for j, per in enumerate([p, 10.89426]):
        for i, data in enumerate([z, a, b]):
            t, y, e = data
            f = (t - 60000) / per % 1
            x = ax[(0,2,3)[i], j]
            s = 100 if i == 0 else 1
            for k, c, mark, name in (
                [(0, "#176589", "o", "Early"), (1, "#bc5024", "s", "Late")]
                if i == 0
                else [(0, "#197360", "o", "")]
            ):
                m = (
                    ((t >= (t.min() + t.max()) / 2) == k)
                    if i == 0
                    else np.ones(len(t), bool)
                )
                x.errorbar(
                    f[m],
                    y[m] * s,
                    yerr=e[m] * s,
                    fmt=mark,
                    color=c,
                    ms=3 if i == 0 else 5,
                    elinewidth=0.8,
                    alpha=0.8,
                    label=name,
                )
            chi, u = bands(*data, per, h=1 if i else 2)
            g = np.linspace(0, 1, 401)
            yfit = u[0] + u[1] * np.cos(g * 2 * np.pi) + u[2] * np.sin(g * 2 * np.pi)
            if not i:
                yfit += u[3] * np.cos(g * 4 * np.pi) + u[4] * np.sin(g * 4 * np.pi)
            x.plot(g, s * yfit, "-", color="#182838", lw=1.5)
            x.set(xlim=(-0.025, 1.025), ylim=[(-4.75, 3.55), (-51, 86), (2.3, 6.85)][i])
            if i == 2 and j == 0:
                jgap = np.argmax(np.diff(np.sort(f)))
                lo, hi = np.sort(f)[jgap:jgap+2]
                x.axvspan(lo, hi, color="#edcc85", alpha=.24, lw=0)
                x.text((lo+hi)/2, 2.60, "Gap in measured iron widths", ha="center", fontsize=8)
            dof = len(t) - len(u) - int(i == 0 and j == 0)
            x.text(.025, .87, f"χ² = {chi:.1f} / {dof} dof", transform=x.transAxes,
                   fontsize=9, bbox=dict(facecolor="white",alpha=.8,edgecolor="none",pad=.5))
            if j == 0:
                x.set_ylabel(
                    ["Gaia G change (%)", "Field (kG)", "Iron strength (Å)"][i]
                )
            if i == 2:
                x.set_xlabel("Phase from barycentric MJD 60000")
            x.spines[["top", "right"]].set_visible(False)
            x.grid(axis="y", alpha=0.12)
    # After fitting camera-season means on the same original exposures,
    # show the free ground wave beneath Gaia, including the published rival.
    from ground import waves
    g = np.linspace(0,1,401)
    for j, result in enumerate(survey):
        x = ax[1,j]
        phi,y,w,month = result["data"]
        for k in range(16):
            use = (phi >= k/16) & (phi < (k+1)/16)
            avg = np.average(y[use],weights=w[use])
            scores = np.bincount(month[use],weights=w[use]*(y[use]-avg))
            n = len(np.unique(month[use]))
            err = max(w[use].sum()**-.5,
                      np.linalg.norm(scores)*np.sqrt(n/(n-1))/w[use].sum())
            x.errorbar((k+.5)/16,avg*1000,yerr=err*1000,color="#197360",
                       elinewidth=1.2,fmt="o",ms=4)
        x.plot(g,1000*waves(g)@result["c"],color="#182838",lw=1.5)
        x.set(xlim=(-.025,1.025),ylim=(-100,96))
        x.text(.025,.84,["3,690 exposures","Same data, Δχ² = +136"][j],
               transform=x.transAxes,fontsize=9)
        x.spines[["top","right"]].set_visible(False)
        x.grid(axis="y",alpha=.12)
    ax[1,0].set_ylabel("ASAS-SN g (µJy)")
    ax[0, 0].set_title("8.9026 days  /  Gaia clock", loc="left", weight="bold")
    ax[0, 1].set_title("10.89426 days  /  published example", loc="left", weight="bold")
    ax[0, 0].legend(frameon=False, loc="upper right", fontsize=8, ncol=2)
    fig.suptitle(
        "WD 0816−310    •    Two telescopes see the same clock",
        fontsize=15,
        weight="bold",
    )
    fig.savefig(HERE / "scars.png", dpi=165)
