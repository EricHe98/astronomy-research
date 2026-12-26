"""Apply the population F146 template to a separate star. No per-star infrared fit."""
import argparse
import json

import numpy as np

from november import HERE, design, mag, phase, sun_delay


def estimate(row):
    t=np.asarray([row.mid_mjd_utc])
    phi=phase(row,t,sun_delay(t))
    b=np.asarray(json.loads((HERE/"november.json").read_text())["RRab"]["full"])
    delta=mag(1+design(phi,row.amplitude)@b)
    drift=abs(row.mid_mjd_utc-49999.5-row.maximum)*row.period_error/row.period**2
    return dict(phase=float(phi[0]),formal_drift_cycles=drift,
                single_minus_mean_mag=float(delta[0]),estimated_mean_ab=row.ab-float(delta[0]),
                note="Research diagnostic only. Use a secure identity and an unremarked OGLE RRab. "
                     "This omits absolute calibration, blending, period changes and differential extinction.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name,desc in [("ra","ICRS right ascension, degrees"),("dec","ICRS declination, degrees"),
                      ("period","OGLE period in days"),("period_error","period standard error in days"),
                      ("maximum","OGLE I maximum as HJD minus 2450000"),("amplitude","peak-to-peak I magnitude"),
                      ("mid_mjd_utc","Roman exposure midpoint as MJD UTC"),("ab","measured F146 AB magnitude")]:
        p.add_argument("--"+name.replace("_","-"),dest=name,type=float,required=True,help=desc)
    a=p.parse_args()
    if not (0<=a.ra<360 and -90<=a.dec<=90 and 0<a.period<2 and 0<a.amplitude<2 and
            0<=a.period_error<.01 and 0<a.maximum<100000 and 50000<a.mid_mjd_utc<100000 and np.isfinite(a.ab)):
        p.error("Check coordinates, clock units, epoch convention and F146 measurement")
    result=estimate(a)
    if result["formal_drift_cycles"]>=.05:
        p.error("Accumulated formal drift falls outside the study's primary sample")
    print(json.dumps(result,indent=2))
