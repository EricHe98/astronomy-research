"""Lock the sky-only prediction before comparing the individual radial velocities."""

import json
import numpy as np
from sky import get, design, fit, blind, perspective, stats, ROOT, P, REF


def blocks(d):
    return np.unique(np.floor((d.mjd.to_numpy() - REF) / 182.625), return_inverse=True)[
        1
    ]


def flips(d, y):
    a = design(d)
    q = np.linalg.qr(a)[0]
    group = blocks(d)
    m = max(group) + 1
    assert 11 <= m <= 16
    # Exact signs, quotienting out global reversal. Retain all nuisance fits.
    signs = 1.0 - 2.0 * ((np.arange(2 ** (m - 1))[:, None] >> np.arange(m)) & 1)
    r = y - q[:, :5] @ (q[:, :5].T @ y)
    # Compare extra sums of squares, with a common denominator.
    gain = np.sum(((r * signs[:, group]) @ q[:, 5:]) ** 2, axis=1)
    return [int((gain[1:] >= gain[0] - 1e-9).sum()), len(gain) - 1]


def forecast():
    d = get("wolf")
    y = d.al.to_numpy() - perspective(d)
    b, r, s, g = fit(d, y=y)

    def info(mask):
        c = fit(d[mask], y=y[mask])[0]
        return stats(c)

    group = blocks(d)
    half = d.mjd.to_numpy() < REF
    dels = np.array([info(group != j) for j in np.unique(group)])
    dels[:, -1] = stats(b)[-1] + (dels[:, -1] - stats(b)[-1] + 0.25) % 0.5 - 0.25
    err = dels.std(axis=0) * np.sqrt(len(dels) - 1)
    ans = dict(
        period_d=P,
        ref_mjd_tdb=REF,
        n=len(d),
        sky=b.tolist(),
        scale=s,
        gain=g,
        labels="major_mas minor_mas parallax_mas tilt_deg dark_mass_solar K_km_s receding_phase_mod_half".split(),
        prediction=stats(b).tolist(),
        semesters=len(dels),
        delete_error=err.tolist(),
        early=info(half).tolist(),
        late=info(~half).tolist(),
        exceed_and_total=flips(d, y),
    )
    return ans


if __name__ == "__main__":
    import sys

    record = forecast()
    print(json.dumps(record, indent=1))
    if "--freeze" in sys.argv:
        with open(ROOT / "prediction.json", "x", encoding="utf8", newline="\n") as out:
            out.write(json.dumps(record, indent=2, allow_nan=False) + "\n")
