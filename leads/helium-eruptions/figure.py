from assess import HERE
from pulses import wave
from scipy.ndimage import median_filter
import numpy as np, pandas as pd
import matplotlib.pyplot as plt


def draw():
    a = pd.read_csv(HERE / "events.csv.gz").query("kind=='ffi'")
    e = pd.read_csv(HERE / "rises.csv").set_index("event")
    m = pd.read_csv(HERE / "measurements.csv").set_index("event")
    images = pd.read_csv(HERE / "images.csv").set_index("event")
    w = pd.read_csv(HERE / "wave.csv").set_index("event")
    fig = plt.figure(figsize=(12, 8.1), layout="constrained")
    g = fig.add_gridspec(2, 2, width_ratios=[1.32, 1], height_ratios=[1, 1.14])
    u = fig.add_subplot(g[0, 0])
    v = fig.add_subplot(g[1, 0])
    r = fig.add_subplot(g[0, 1])
    lower = g[1, 1].subgridspec(3, 2)
    blue = "#11638e"
    teal = "#008679"
    orange = "#c25a23"
    colors = [blue, teal, orange]
    ids = ["kl81_35222", "kl83_35777", "kl85_36302"]
    for n, k in enumerate(ids):
        q = a[a.event == k].copy()
        q.t -= e.loc[k, "time"]
        q.y -= q.loc[q.t.between(-2.3, -1.5), "y"].median()
        b = q.groupby(np.floor(q.t * 12)).agg(
            t=("t", "mean"), y=("y", "mean"), se=("y", "sem")
        )
        color = colors[n]
        name = ["81", "83", "85 • review"][n]
        # Do not join points across missing two-hour bins.
        for j, (_, seg) in enumerate(b.groupby((b.index.to_series().diff()>1).cumsum())):
            u.errorbar(24*seg.t, seg.y, yerr=seg.se, fmt=".-", lw=1.2,
                       markersize=4, color=color, label=name if j==0 else None)
        if n == 1:
            u.axvspan(7.58,12.85, color=teal, alpha=.07)
            u.text(10.2,-5,"83 gap",ha="center",color=teal,fontsize=8)
        z = m.loc[k]
        v.errorbar(
            np.array([-9, 9, 27]) + 1.1 * (n - 1),
            z[["p", "a", "b"]].astype(float),
            yerr=z[["pse", "ase", "bse"]].astype(float),
            fmt=["o", "s", "^"][n],
            capsize=4,
            ms=7,
            color=color,
        )
        # Constant fractional modulation fitted on the late window, projected back to the rise.
        ratio = z.rise / z.plateau
        v.errorbar(
            9 + 1.1 * (n - 1),
            z.b * ratio,
            yerr=z.bse * ratio,
            fmt="D",
            color=color,
            mfc="white",
            capsize=3,
            ms=6,
        )
    u.set_title("A   Three separate eruptions", loc="left", weight="bold")
    u.legend(ncol=3, frameon=False, fontsize=9, loc="upper left")
    u.set(ylabel="Brightening (electrons/s)", ylim=(-9, 58))
    v.set_title("B   Strength of the 25.5-minute wave", loc="left", weight="bold")
    v.set(
        ylabel="Semi-amplitude (electrons/s)",
        xlabel="Hours from the halfway point of the rise",
        ylim=(-.75, 2.94),
    )
    v.text(
        -17, 2.65, "Open diamonds  •  if the wave tracked the excess light", fontsize=9
    )
    for ax in [u, v]:
        ax.axvspan(18, 36, color="#e1f1f6", zorder=-10)
        ax.axvline(0, color="#334155", ls=":", lw=1)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set(xlim=(-20, 39), xticks=[-18, -9, 0, 9, 18, 27, 36])
    for n, k in enumerate(ids):
        q = a[a.event == k]
        t = e.loc[k, "time"]
        # Plot point frequencies, not overlapping band maxima.
        for j, when in enumerate([-0.375, 1.125]):
            h = q[(q.t >= t + when - 0.375) & (q.t < t + when + 0.375)]
            y = h.y.values
            ok = abs(y - median_filter(y, size=7)) < 8 * max(
                0.1, np.median(abs(np.diff(y)))
            )
            f = np.arange(48.0, 65.0, 0.025)
            _, score = wave(h.t.values[ok], y[ok], f)
            r.plot(
                f,
                score,
                color=colors[n],
                ls="-" if j else "--",
                lw=1.55 if j else 1,
                alpha=1 if j else 0.7,
            )
    r.set_title("C   A narrow peak follows the rise", loc="left", weight="bold")
    r.set(xlabel="Cycles per day", ylabel="Wave score", ylim=(0, 85))
    r.axvspan(55, 58, color="#e1f1f6", zorder=-10)
    r.text(48, 73, "Solid   18–36 h", fontsize=9)
    r.text(48, 65, "Dashed   −18–0 h", fontsize=9)
    r.spines[["top", "right"]].set_visible(False)
    columns = [[], []]
    maps = [None, None]
    for row, k in enumerate(ids):
        for col, data in enumerate([images.loc[k].values, w.loc[k].values[2:]]):
            ax = fig.add_subplot(lower[row, col])
            lim = 10 if not col else 0.45
            columns[col].append(ax)
            maps[col] = ax.imshow(
                data.astype(float).reshape(7, 7),
                origin="lower",
                cmap="RdBu_r",
                vmin=-lim,
                vmax=lim,
            )
            ax.scatter(
                w.loc[k, "x"],
                w.loc[k, "y"],
                s=145,
                edgecolors="#192331",
                facecolors="none",
                linewidths=1.3,
            )
            ax.set(xticks=[], yticks=[])
            if not row:
                ax.set_title(
                    ["D   Brightening", "25.5-min wave"][col],
                    loc="left",
                    weight="bold",
                    size=11,
                )
            if not col:
                ax.set_ylabel(["81", "83", "85 • review"][row],fontsize=9)
    for col, artist in enumerate(maps):
        cb = fig.colorbar(artist, ax=columns[col], shrink=.78, pad=.03, extend="both")
        cb.set_label("electrons/s per pixel",fontsize=9)
        cb.ax.tick_params(labelsize=8)
    fig.suptitle(
        "KL Dra   /   Does the 25.5-minute wave grow faster than the disk brightens?",
        weight="bold",
        fontsize=16,
    )
    fig.savefig(HERE / "eruption.png", dpi=160)


if __name__ == "__main__":
    draw()
