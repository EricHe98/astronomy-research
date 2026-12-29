"""Point forecasts from Borkovits et al. 2022, MNRAS 515, 3773, Tables 1–3.
Time in BJD minus 2400000. Distance unit = initial inner semimajor axis.
The medians are rounded marginals. They are not joint orbit samples.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# Epoch, inner/outer (period, e, periastron angle, inclination, periastron date, node),
# q_in, q_out, fractional radii, fluxes Kepler and TESS, outer size in solar radii,
# distance in pc. No TESS model in Table 2 for KIC 6964043, reuse optical for sizing.
SYSTEMS = {
    6964043: (
        55182.0,
        (10.69787, 0.03687, 75.46, 88.797, 55184.3510, 0),
        (239.2519, 0.47806, 311.41, 89.811, 55110.444, -4.023),
        0.972,
        0.866,
        (0.0274, 0.0266),
        (0.0203, 0.0174, 0.9623),
        (0.0203, 0.0174),
        209.8,
        2162,
    ),
    5653126: (
        54953.0,
        (38.44825, 0.2935, 304.36, 87.128, 54949.355, 0),
        (971.39, 0.1787, 323.90, 87.608, 55481.39, -12.344),
        0.736,
        0.418,
        (0.0315, 0.0188),
        (0.6875, 0.1588, 0.1532),
        (0.4995, 0.1227),
        675.8,
        1296,
    ),
    5731312: (
        54953.0,
        (7.946521, 0.45866, 206.82, 87.378, 54967.5686, 0),
        (917.00, 0.5745, 36.06, 67.649, 54830.70, 35.18),
        0.665,
        0.120,
        (0.0399, 0.0277),
        (0.8986, 0.0984, 0.0031),
        (0.8774, 0.1194),
        448.0,
        351,
    ),
    8023317: (
        54953.0,
        (16.57544, 0.27889, 152.90, 87.019, 54975.7719, 0),
        (605.4, 0.252, 159.14, 71.836, 55023.12, -55.25),
        0.303,
        0.079,
        (0.0600, 0.0121),
        (0.9978, 0.0021, 0.0001),
        (0.8479, 0.0023),
        368.1,
        753,
    ),
}


def state(t, el, a):
    p, e, w, i, tau, node = el
    m = 2 * np.pi * ((t - tau) / p % 1)
    E = brentq(lambda x: x - e * np.sin(x) - m, -1, 8)
    w, i, node = np.deg2rad([w, i, node])
    u = np.array([np.cos(node), np.sin(node), 0])
    v = np.array([-np.sin(node) * np.cos(i), np.cos(node) * np.cos(i), np.sin(i)])
    x = a * (u * np.cos(w) + v * np.sin(w))
    y = a * (-u * np.sin(w) + v * np.cos(w)) * np.sqrt(1 - e**2)
    r = x * (np.cos(E) - e) + y * np.sin(E)
    dr = (-x * np.sin(E) + y * np.cos(E)) * 2 * np.pi / p / (1 - e * np.cos(E))
    return r, dr


def overlap(d, a, b):
    if d >= a + b:
        return 0.0
    if d <= abs(a - b):
        return np.pi * min(a, b) ** 2
    x = (a * a - b * b + d * d) / (2 * d)
    return (
        a * a * np.arccos(x / a)
        + b * b * np.arccos((d - x) / b)
        - d * np.sqrt(a * a - x * x)
    )


def predict(k, end=62500, rtol=3e-11, sample=None, geometry=False):
    epoch, inner, outer, q, Q, radii, kep, tess, ar, pc = SYSTEMS[k]
    g = (2 * np.pi / inner[0]) ** 2
    a = (1 + Q) ** (1 / 3) * (outer[0] / inner[0]) ** (2 / 3)
    r, v = state(epoch, inner, 1)
    R, V = state(epoch, outer, a)
    ma, mb = 1 / (1 + q), q / (1 + q)

    def rhs(t, s):
        # Inner relative vector r=Ab-Aa and Jacobi vector R=B-barycentre(Aa,Ab)
        r, R = s[:3], s[3:6]
        x = R + mb * r
        y = R - ma * r
        fa = x * (x @ x) ** (-1.5)
        fb = y * (y @ y) ** (-1.5)
        d = np.empty(12)
        d[:6] = s[6:]
        d[6:9] = g * (Q * (fb - fa) - r * (r @ r) ** (-1.5))
        d[9:] = -g * (1 + Q) * (ma * fa + mb * fb)
        return d

    def minimum(t, s):
        return s[:2] @ s[6:8]

    minimum.direction = 1
    sol = solve_ivp(
        rhs,
        (epoch, end),
        np.r_[r, R, v, V],
        rtol=rtol,
        atol=rtol / 100,
        events=minimum,
        dense_output=sample is not None,
        method="DOP853",
    )
    assert sol.success
    if sample is not None:
        # sample supplied on the Kepler-corrected clock. Invert the outer
        # light time before projecting the primary and the centre of light.
        assert min(sample) >= epoch and max(sample) <= end
        obs=sample
        for _ in range(3):
            row=sol.sol(obs)
            obs=sample+row[5]*Q/(1+Q)*ar/a*695700/299792.458/86400
        scale=ar/a*695700/86400
        return np.c_[-mb*row[8]*scale,-Q/(1+Q)*row[11]*scale,row[:2].T,row[3:5].T]
    out = []
    for t, y in zip(sol.t_events[0], sol.y_events[0]):
        # Observer at negative z. Add outer-orbit light travel time.
        t -= y[5] * Q / (1 + Q) * ar / a * 695700 / 299792.458 / 86400
        j = int(y[2] > 0)
        d = np.hypot(*y[:2])
        area = overlap(d, *radii)
        flux = (kep if t < 56500 else tess)[j]
        depth = 1000 * area * flux / (np.pi * radii[j] ** 2)
        width = 48 * np.sqrt(max(0, sum(radii) ** 2 - d * d)) / np.hypot(*y[6:8])
        if geometry:
            # Radial distance, projected speed and inner tilt at conjunction.
            ang=np.cross(y[:3],y[6:9])
            out.append((t,j,d/sum(radii),depth,width,np.linalg.norm(y[:3]),np.linalg.norm(y[6:8]),ang[2]/np.linalg.norm(ang)))
        else:
            out.append((t, j, d / sum(radii), depth, width))
    return np.array(out)


def axis(k):
    *_, Q, radii, kep, tess, ar, pc = SYSTEMS[k]
    return 1000 * ar * 695700 / 149597870.7 / pc * abs(Q / (1 + Q) - kep[2])


if __name__ == "__main__":
    for k in SYSTEMS:
        print(k, axis(k), flush=True)
        rows = predict(k)
        for mid in (55300, 58700, 59400, 59800, 60350, 60530, 61250, 62000):
            print(
                mid,
                *[
                    np.round(np.median(r, axis=0)[2:], 3)
                    for r in [
                        rows[(abs(rows[:, 0] - mid) < 45) & (rows[:, 1] == j)]
                        for j in (0, 1)
                    ]
                ]
            )
        print("last", rows[rows[:, 3] > 0][-1], flush=True)
