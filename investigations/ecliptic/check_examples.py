"""Offline verification of the released states, residuals and detector coverage."""
import csv
import json
from math import sqrt, isclose
from pathlib import Path

OUT = Path(__file__).resolve().parent / "evidence"
# Solar gravitational parameter expressed in au^3/day^2 (IAU nominal value).
MU = 1.3271244e20 * 86400**2 / 149597870700**3


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_state(state):
    x, v = state["xyz_au"], state["velocity_au_day"]
    r = sqrt(sum(y*y for y in x))
    speed2 = sum(y*y for y in v)
    h2 = r*r*speed2 - sum(a*b for a,b in zip(x,v))**2
    a = 1/(2/r-speed2/MU)
    e = sqrt(1-h2/(a*MU))
    for field, value in (("a_au",a), ("r_au",r), ("q_au",a*(1-e)), ("Q_au",a*(1+e))):
        require(isclose(state[field],value,rel_tol=1e-8),f"Inconsistent {field}")
    require(a>0 and e<1 and state["integrator_difference_mas"]<1, "Failed propagation check")


def main():
    tracks = json.loads((OUT / "orbit_compatibility.json").read_text())["tracks"]
    audit = json.loads((OUT / "orbit_audit.json").read_text())
    require(audit["max_differential_delta_km"] < 1, "Observer disagreement")
    primary, pairs = [], []
    for i in range(1,9):
        name = f"NMSR{i:02d}"
        rec = tracks[name]
        solutions = rec["solutions"]
        for key, state in solutions.items():
            check_state(state)
            require(state["accepted"] == (state["chi2"] < rec["chi2_limit"] and state["max_abs_z"] < 3),
                    f"{name} {key} decision mismatch")
        if solutions["inner_a"]["accepted"]:
            require(solutions["inner_a"]["a_au"] <= 29.9, name)
            primary.append(name)
        if all(solutions[k]["accepted"] for k in ("inside","outside")):
            require(solutions["inside"]["Q_au"] < 29.9 and solutions["outside"]["q_au"] > 30.1, name)
            require(all(audit["tracks"][name][k][m]["passes"] for k in ("inside","outside")
                        for m in ("jpl_mid","uniform_stack")), name)
            pairs.append(name)
    require(primary == ["NMSR02","NMSR06","NMSR07","NMSR08"], "Primary screen changed")
    require(pairs == ["NMSR06","NMSR07","NMSR08"], "Paired examples changed")
    with (OUT / "nmsr08_f158_positions.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    usable = [r for r in rows if min(float(r[k+"_x"]) for k in ("inside","outside")) >= 5
              and r["hga"] == "False"]
    require(len(rows)==48 and usable==rows[:12], "Edge geometry changed")
    print("Primary inner-axis examples:", ", ".join(primary))
    print("Both radial ranges pass:", ", ".join(pairs))
    print("NMSR08: 12/48 F158 exposures with a common 5-pixel margin")


if __name__ == "__main__":
    main()
