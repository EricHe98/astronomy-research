"""Retrospective mutual gravity on the observed arc. Distances km, time days."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
import erfa
from dynamics import MJD0, AU, C
from models import Analysis

# Radius estimates in m at 5% reflectivity, density in kg/m^3.
RADII = np.array([771.0, 67.0, 73.0])
GM = 6.67430e-11 * 4 * np.pi / 3 * 1600 * RADII**3  # m^3/s^2


class Arc:
    """Integrate B-primary and C-B from the first resolved observation.

    The old release law only parametrizes osculating states there. Propagating
    point masses through a coincident origin would be singular. The external
    tidal tensor is common to both offsets. Internal pair forces are exact.
    """

    def __init__(self, orbit, epochs):
        self.o = orbit
        _, tai = erfa.utctai(MJD0, np.array(epochs))
        emit = tai + 32.184 / 86400 - np.array([orbit.project(e)[1] for e in epochs]) / C
        self.t = emit
        self.start = orbit.state(emit[0])[1][:, :6] * (AU / 1000)
        ts = np.linspace(*emit[[0, -1]], 501)
        self.tide = CubicSpline(
            ts, np.array([orbit.gravity(t, orbit.state(t)[0][:3])[1] for t in ts])
        )
        self.sky = (
            orbit.matrix(epochs)[:, :, :6]
            @ np.linalg.inv(np.stack([orbit.state(t)[1][:, :6] for t in emit]))
        )[:, :, :3] * (1000 / AU)

    def seed(self, u):
        t = u[0]

        def impulse(date):
            return self.start @ self.o.impulse(date)[:6, :3]

        d = impulse(t)
        return d @ u[1:], np.c_[(impulse(t + 0.01) - impulse(t - 0.01)) @ u[1:] / 0.02, d]

    def calculate(self, p, gm, step=36, n=None):
        a, A = self.seed(p[:4])
        b, B = self.seed(p[4:])
        init = np.zeros((2, 2, 3, 9))
        init[:, 0, :, 0], init[:, 1, :, 0] = a.reshape(2, 3), b.reshape(2, 3)
        init[:, 0, :, 1:5], init[:, 1, :, 5:] = A.reshape(2, 3, 4), B.reshape(2, 3, 4)
        m0, m1, m2 = gm * (86400.0**2 / 1e9)
        # Pair vectors B-P, C-B, C-P. Subtract each origin's acceleration.
        matrix = np.array([[-m0 - m1, m2, -m2], [m0, -m1 - m2, -m0]])

        def rhs(t, u):
            r, v = u.reshape(2, 2, 3, 9)
            q = np.stack([r[0], r[1], r[0] + r[1]])
            x = q[:, :, 0]
            rr = (x * x).sum(axis=1)
            force = q / rr[:, None, None] ** 1.5
            grad = (force[:, :, 1:] * x[:, :, None]).sum(1) / rr[:, None]
            force[:, :, 1:] -= 3 * x[:, :, None] * grad[:, None, :]
            acc = self.tide(t) @ r + (matrix @ force.reshape(3, -1)).reshape(r.shape)
            return np.r_[v.ravel(), acc.ravel()]

        t = self.t[:n]
        sol = solve_ivp(
            rhs,
            t[[0, -1]],
            init.ravel(),
            method="DOP853",
            t_eval=t,
            rtol=1e-9,
            atol=1e-10,
            max_step=step,
        )
        assert sol.success
        y = sol.y.T.reshape(len(t), 2, 2, 3, 9)[:, 0]
        out = self.sky[:n, None] @ y
        return out[:, :, :, 0], out[:, :, :, 1:]

    def fit(self, obs, p, gm, n, step=36):
        last = None

        def run(x):
            nonlocal last
            if last is None or not np.array_equal(x, last[0]):
                y, j = self.calculate(x, gm, step, n)
                residual = (y - obs[:n, :, 1:3]) / obs[:n, :, 3:]
                last = (x.copy(), y, j, residual, (j / obs[:n, :, 3:, None])[:n].reshape(-1, 8))
            return last

        fit = least_squares(
            lambda x: run(x)[3][:n].ravel(),
            p,
            jac=lambda x: run(x)[4],
            x_scale="jac",
            ftol=1e-9,
            xtol=1e-10,
        )
        assert fit.success
        x, y, j, r, m = run(fit.x)
        y, j = self.calculate(x, gm, step)
        cov = j @ np.linalg.inv(m.T @ m) @ j.transpose(0, 1, 3, 2)
        err = obs[-1, :, 1:3] - y[len(obs) - 1]
        score = np.array(
            [
                d @ np.linalg.solve(c + np.diag(z**2), d)
                for d, c, z in zip(err, cov[len(obs) - 1], obs[-1, :, 3:])
            ]
        )
        return x, y, cov, np.sum(r[:n] ** 2, axis=(0, 2)), score


def compare(o, inner, pair, branches, bspan, future, scales=(0, 0.5, "primary", 1, 2)):
    obs = np.stack([inner, pair], axis=1)
    arc = Arc(o, np.r_[inner[:, 0], future])

    def start(table, span):
        _, t, v = Analysis(o, table[:-1]).search(*span)[0]
        return np.r_[t, v]

    nominal = []
    for branch in branches:
        x = np.r_[start(inner, bspan), start(pair, branch)]
        base = arc.calculate(x, GM * 0)[0][8]
        for scale in scales:
            gm = GM * scale if scale != "primary" else GM * np.array([1.0, 0.0, 0.0])
            u, y, cov, cost, score = arc.fit(obs, x, gm, 8)
            z, p, q, joint, _ = arc.fit(obs, u, gm, 9)
            print(
                "GM scale, branch, old costs, May forecast, miss, scores, joint costs, Jan/Apr gap and local errors",
                scale,
                branches.index(branch),
                cost.round(3),
                y[8].round(4),
                np.linalg.norm(y[8] - obs[8, :, 1:3], axis=1).round(4),
                score.round(3),
                joint.round(3),
                np.c_[-p[9:, 1, 0], np.sqrt(q[9:, 1, 0, 0])].round(3),
                flush=True,
            )
            if scale == 0:
                np.testing.assert_allclose(base, y[8], atol=0.0001)
                np.testing.assert_allclose(
                    score[1], [9.569, 4.312][branches.index(branch)], atol=0.01
                )
            if scale == "primary":
                start_shift = arc.calculate(x, gm)[0][8] - arc.calculate(x, GM * 0)[0][8]
                print("Fixed earlier states, gravity change", start_shift)
            if scale == 1:
                print("Change from no internal force, May arcsec", (y[8] - base).round(5))
                np.testing.assert_allclose(
                    [score[1], *joint],
                    [[6.065, 7.553, 10.142], [5.991, 7.587, 10.858]][branches.index(branch)],
                    atol=0.04,
                )
                nominal.append((y[8], cov[8], score, joint, p[9:], q[9:]))
                delta = arc.calculate(z, gm, step=16)[0] - p
                print("step disagreement", np.max(abs(delta)))
                assert abs(delta).max() < 0.0003
                print(
                    "Nominal B forecast and C-B errors",
                    p[9:, 0].round(4),
                    np.sqrt(cov[8, 1].diagonal()),
                )
                assert branch[0] < u[4] < branch[1] and branch[0] < z[4] < branch[1]
    return nominal
