"""Test differential separations published by Zurlo et al. MNRAS 480, 236, Table 4.
Date JD-2457112.65, east and north measured and modeled, mas.
"""

import numpy as np

Z = np.array(
    [
        [-729.18, -10522.31, -10524.68, 1925.77, 1915.09],
        [0, -3001.82, -3001.07, 379.40, 380.93],
        [294.20, -299.14, -299.21, -764.09, -763.09],
        [324.22, 34.72, 34.02, -539.18, -538.46],
        [336.23, 221.02, 221.20, -468.93, -469.87],
        [363.12, 730.88, 730.35, -386.63, -387.75],
        [382.08, 1140.03, 1141.57, -402.02, -401.59],
        [478.34, 3026.99, 3027.37, -1247.22, -1247.48],
        [720.09, 4332.93, 4335.53, -1170.17, -1166.40],
        [806.93, 6222.03, 6212.18, -1593.26, -1584.91],
    ]
)

from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.optimize import least_squares

# Fig 6 y intervals measured from vector error bars, last from section 4.2.
SIG = np.array([3, 0.7, 0.5, 0.5, 0.5, 0.5, 1.2, 0.7, 3, 10.0])
JD0 = 2457112.65
NEAR = 7
MU = np.array([3776.07 - 1.65, 2.79 - 766.06])
REFPI = 767.33 - 3.25


def epoch(eso):
    rows = eso[
        (eso.dp_type == "OBJECT,CENTER")
        & (eso.prog_id == "097.D-0516(B)")
        & eso.det_ndit.isin([20, 40])
        & eso.mjd_obs.between(57589, 57591)
    ]
    assert len(rows) == 10 and rows.dp_id.nunique() == 10
    # Five paired 40x16 and 20x32 s sequences, no dead time. Also test the interval edges.
    return rows.mjd_obs.mean() + 320 / 86400 - 57112.15


def pf(offset):
    x, y, z = get_body_barycentric(
        "earth", Time(JD0 + offset, format="jd", scale="utc")
    ).xyz.to_value("au")
    r, d = np.deg2rad([217.39278333, -62.676364])
    return np.array(
        [
            x * np.sin(r) - y * np.cos(r),
            (x * np.cos(r) + y * np.sin(r)) * np.sin(d) - z * np.cos(d),
        ]
    ).T


def arrays(when):
    """Change one epoch of the tabulated trajectory. Keep the small published per-date corrections."""
    t = Z[:, 0].copy()
    t[NEAR] = when
    p = pf(t)
    model = Z[:, [2, 4]]
    u = model * (1 - 30.6**2 / np.sum(model**2, axis=1)[:, None])
    move = (t - Z[:, 0])[:, None] * MU / 365.25 - REFPI * (p - pf(Z[:, 0]))
    return u + move, p, t, move[NEAR]


def refit(when, keep=None, pi=None, method="xy", floor=0, clean=False, offsets=False):
    """Signed lens strength is a diagnostic. Only positive values describe a physical lens."""
    u, p, t, move = arrays(when)
    if keep is None:
        keep = np.ones(len(t), dtype=bool)
    if clean:
        # No tabulated *model* values. Use a rectilinear barycentric path plus annual parallax.
        u = np.array([-2641.0, -189.0]) + t[:, None] * MU / 365.25 - REFPI * p
    sig = np.hypot(SIG, floor)
    data = Z[:, [1, 3]]

    def prediction(par):
        d = u + par[:2] + par[2:4] * (t[:, None] - 330) / 365.25 - par[4] * p
        r2 = np.sum(d**2, axis=1)
        return d * (0.5 + 0.5 * np.sqrt(1 + 4 * par[5] * 30.6**2 / r2[:, None])) + (
            np.isin(np.arange(len(t)), [2, 3, 4])[:, None] * par[6:8] if offsets else 0
        )

    def residual(par):
        v = prediction(par)
        if method == "radial":
            z = (np.linalg.norm(v, axis=1) - np.linalg.norm(data, axis=1)) / sig
        else:
            z = (v - data) / sig[:, None]
        out = z[keep].ravel()
        if pi is not None:
            out = np.r_[out, (par[4] + REFPI - pi[0]) / pi[1]]
        return out

    a = least_squares(
        residual,
        np.r_[np.zeros(5), 1.0, np.zeros(2 if offsets else 0)],
        bounds=(-50.0, 50.0),
        x_scale="jac",
        diff_step=1e-5,
    )
    assert a.success
    v = a.x
    chi = 2 * a.cost
    cov = np.linalg.pinv(a.jac.T @ a.jac)
    factor = 30.6**2 / (8.144 * (REFPI + v[4]))
    error = np.sqrt(cov[5, 5]) * factor
    return dict(
        pi=v[4] + REFPI,
        mpi=np.sqrt(cov[4, 4]),
        mass=v[5] * factor,
        error=error,
        cost=chi,
        dof=len(a.fun) - len(v),
        model=prediction(v),
        move=move,
        resid=prediction(v) - data,
    )


def relative(when, b, lens):
    # Independent position prediction using the DR4 lens and HST five-parameter source.
    _, p, t, _ = arrays(when)
    dt = (JD0 + t - 2457936.875) / 365.25
    r, d = np.deg2rad([217.39278333, -62.676364])
    da, dec = np.deg2rad([lens.ra, lens.dec])
    da -= r
    pos = np.array(
        [
            np.cos(dec) * np.sin(da),
            np.cos(d) * np.sin(dec) - np.sin(d) * np.cos(dec) * np.cos(da),
        ]
    )
    pos = (
        np.rad2deg(
            pos / (np.sin(d) * np.sin(dec) + np.cos(d) * np.cos(dec) * np.cos(da))
        )
        * 3600000.0
    )
    mu = np.array([lens.pmra, lens.pmdec])
    mu = mu + da * np.sin(d) * np.array([-mu[1], mu[0]])
    lenspos = (
        pos + mu * (dt + dt**2 * 22 * 1.0227e-6 * 0.768)[:, None] + p * lens.parallax
    )
    return b[:2] + dt[:, None] * b[2:4] + b[4] * p - lenspos


def external(when, b, lens, cal, variants, cameras=False):
    """Retrospective transfer. Free registration removes the two constant position errors.
    Marginalize source linear-motion and parallax errors as *correlated* sky shifts.
    No shared March 2013 datum. Linearize lensing about the HST+DR4 trajectory.
    """
    dr = relative(when, b, lens)[1:]
    _, p, t, _ = arrays(when)
    u = 8.144 * (lens.parallax - b[4]) * dr / np.sum(dr**2, axis=1)[:, None]
    f = np.tile(np.eye(2), (9, 1))
    dt = np.repeat((t[1:] - 330) / 365.25, 2)
    A = np.c_[f * dt[:, None], p[1:].ravel()]
    # Field covariance plus the mean outer product of reduction shifts.
    C = np.cov(cal[["de", "dn", "dp"]].to_numpy().T) + variants.T @ variants / len(
        variants
    )
    cov = np.diag(np.repeat(SIG[1:] ** 2, 2)) + A @ C @ A.T
    if cameras:
        f = np.c_[f, f * np.repeat(np.isin(np.arange(1, 10), [2, 3, 4]), 2)[:, None]]
    X = np.c_[f, u.ravel()]
    w = np.linalg.inv(cov)
    norm = np.linalg.inv(X.T @ w @ X)
    y = (Z[1:, [1, 3]] - dr).ravel()
    b = norm @ X.T @ w @ y
    r = y - X @ b
    chi = r @ w @ r
    dof = len(y) - len(b)
    return np.array([b[-1], np.sqrt(norm[-1, -1] * max(1, chi / dof)), chi, dof])
