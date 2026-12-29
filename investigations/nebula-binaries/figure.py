"""One figure: raw transits, alignment in three dimensions, and PTB 19."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from models import AlongScan, prepare, waveform

HERE = Path(__file__).resolve().parent


def orbit_panel(ax, transits, row, title):
    g = transits[transits.source_id == row["source_id"]].sort_values("t")
    rows = g[["t", "scan_deg", "parallax_factor", "along_mas", "sigma_mas"]].to_numpy(float)
    m = AlongScan(rows)
    fit = row["blind"]
    cols = m.orbit_cols(fit["period"], fit["eccentricity"], fit["m0"])
    beta, resid, _ = m.solve(cols)
    five_beta, _, _ = m.solve()
    # Show the orbit itself: data minus the five astrometric terms of the
    # full fit, against the Keplerian part at each transit's scan angle.
    signal = cols @ beta[5:]
    shown = m.y - m.base @ beta[:5]
    years = 2010 + m.t / 365.25
    ax.errorbar(years, shown, yerr=m.e, fmt="o", ms=3, color="#2456a6",
                ecolor="#a8bdd8", elinewidth=0.7, capsize=0, label="Gaia transits")
    order = np.argsort(years)
    ax.plot(years[order], signal[order], "-", color="#c0392b", lw=1.2,
            label="blind refit")
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_ylabel("along-scan orbit (mas)", fontsize=9)
    ax.tick_params(labelsize=8)
    ax.grid(alpha=0.2)
    return resid


def main():
    e = json.loads((HERE / "evidence.json").read_text())
    transits = pd.read_csv(HERE / "transits.csv.gz", dtype={"source_id": str})
    by = {r["name"]: r for r in e["part_a"]["orbits"]}
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.2), constrained_layout=True)

    orbit_panel(axes[0, 0], transits, by["WeBo 1"],
                "WeBo 1: 1,406 d orbit inside a thin ring")
    orbit_panel(axes[0, 1], transits, by["NGC 3132"],
                "NGC 3132: 992 d orbit around the wide A star")
    for ax in axes[0]:
        ax.set_xlabel("year", fontsize=9)
        ax.legend(fontsize=8, frameon=False)

    ax = axes[1, 0]
    pairs = [p for p in e["part_a"]["alignment"]["pairs"] if p.get("theta")]
    for i, p in enumerate(pairs):
        color = "#2456a6" if p["usable"] else "#888888"
        lo, hi = p["theta"]
        ax.plot([lo, hi], [p["folded_i"]] * 2, "-", color=color, lw=3, alpha=0.35)
        ax.plot((lo + hi) / 2, p["folded_i"], "o", color=color, ms=7)
        got = p.get("resolved") or p.get("favored")
        angles = " or ".join(f"{b['angle']:.0f}°" for b in p["branches"])
        if got:
            angles += f" \u2192 {got['angle']:.0f}°"
        label = p["name"].replace("MPA J1508-6455", "MPA J1508")
        ax.annotate(f"{label}\n3D {angles}", ((lo + hi) / 2, p["folded_i"]),
                    textcoords="offset points",
                    xytext=(-70, 14) if "MPA" in label else ((8, -24) if "WeBo" in label else (8, 6)),
                    fontsize=8, color=color)
    ax.plot([0, 90], [0, 90], "--", color="#c0392b", lw=1, label="aligned")
    ax.set_xlim(0, 98); ax.set_ylim(0, 98)
    ax.set_xlabel("nebula axis to line of sight (deg)", fontsize=9)
    ax.set_ylabel("folded orbital inclination (deg)", fontsize=9)
    ax.set_title("Two 3D branches; signed velocities choose where they can", fontsize=10, loc="left")
    ax.grid(alpha=0.2); ax.tick_params(labelsize=8); ax.legend(fontsize=8, frameon=False)

    ax = axes[1, 1]
    nom = next(r for r in e["part_b"]["nominations"] if r["name"] == "PTB 19")
    visits = pd.read_csv(HERE / "visits.csv.gz", dtype={"source_id": str})
    g = visits[visits.source_id == nom["source_id"]]
    t, y, err = prepare(g[["t", "flux", "flux_error", "mag"]].to_numpy(float))
    phase = (t / nom["period"]) % 1
    ax.errorbar(phase, y, yerr=err, fmt="o", ms=3.5, color="#2456a6",
                ecolor="#a8bdd8", elinewidth=0.7, label="Gaia G")
    grid = np.linspace(0, nom["period"], 300)
    ax.plot(grid / nom["period"], waveform(grid, nom["period"], nom["beta"]),
            color="#c0392b", lw=1.4, label="two-harmonic fit")
    tess = pd.read_csv(HERE / "tess.csv.gz", dtype={"source_id": str})
    f = tess[tess.source_id == nom["source_id"]].copy()
    # Bin TESS in phase after removing each sector's median, scaled to Gaia
    # by the fitted template amplitude so both share one axis honestly.
    parts = []
    for sector, g in f.groupby("sector"):
        g = g.sort_values("t_tcb").copy()
        z = np.column_stack([np.ones(len(g)), (g.t_tcb - g.t_tcb.mean()) / 10,
                             g[["c1", "c2", "c3"]].to_numpy(float)])
        y = g.flux.to_numpy(float)
        g["rel"] = y - z @ np.linalg.lstsq(z, y, rcond=None)[0]
        parts.append(g)
    f = pd.concat(parts, ignore_index=True)
    alpha = nom["tess"]["target"]["alpha"]
    f["phase"] = (f.t_tcb / nom["period"]) % 1
    bins = f.groupby(np.floor(f.phase * 12)).agg(p=("phase", "median"),
                                                 y=("rel", "median"),
                                                 n=("rel", "size"))
    ax.plot(bins.p, bins.y / alpha if alpha else bins.y, "s", color="#1e8449",
            ms=5, label="TESS, phase-binned (scaled)")
    ax.set_xlabel("phase at 1.68805 d", fontsize=9)
    ax.set_ylabel("relative flux", fontsize=9)
    ax.set_title("PTB 19: Gaia period, recovered in phase by TESS", fontsize=10, loc="left")
    ax.grid(alpha=0.2); ax.tick_params(labelsize=8); ax.legend(fontsize=8, frameon=False)

    fig.savefig(HERE / "nebula-binaries.png", dpi=200)
    print("nebula-binaries.png")


if __name__ == "__main__":
    main()
