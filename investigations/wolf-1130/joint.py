"""Tie each circular sky orbit to a measured velocity sine. No synchronization constraint."""

import json
import numpy as np
import pandas as pd
from sky import ROOT, AU, DAY, YEAR, P, REF, design, plate, perspective, stats, mass
from forecast import blocks

DATA = json.loads((ROOT / "constraints.json").read_bytes())
RAW = pd.read_csv(ROOT / "scans.csv.gz", dtype={"transit_id": str, "source_id": str})
VEL = pd.read_csv(ROOT / "velocities.csv")
NAMES = ["Wolf 1130", "G 203-47", "GJ 207.1", "LHS 1817"]
IDS = [
    "2185710338703934976",
    "1355264565043431040",
    "3223516063958808064",
    "1005873614080407296",
]
PERIODS = [P, 14.909777, 0.60417356, 0.30992678]
PRIMARY = [0.308, 0.27, 0.49, 0.27]
INSTR = ["IGRINS", "RVS", "CARMENES", "TRES"]
RIVAL = [1.24, 0.596111, 0.63, 1.03]
RADII = [0.302, 0.29, 0.48, 0.293]


def readings(i, mode="al"):
    n = {"al": "n", "agis_al": "agis", "all_al": "finite"}[mode]
    d = RAW[(RAW.source_id == IDS[i]) & (RAW[n] >= 3) & RAW[mode].notna()].copy()
    d["al"] = d[mode]
    return d.sort_values("mjd").reset_index(drop=True)


def velocity(i, inst=None):
    v = VEL[(VEL.name == NAMES[i]) & (VEL.inst == (inst or INSTR[i]))].copy()

    def result(d):
        a = 2 * np.pi * d.phase
        x = np.c_[np.ones(len(d)), np.cos(a), np.sin(a)]
        b = np.linalg.lstsq(x, d.dv, rcond=None)[0]
        return np.r_[
            np.linalg.norm(b[1:]),
            np.arctan2(b[2], b[1]) / (2 * np.pi) % 1,
            b[0],
            np.std(d.dv - x @ b),
        ]

    z = result(v)
    days = v.day.unique()
    jack = np.array([result(v[v.day != j]) for j in days])
    return z, jack.std(axis=0) * np.sqrt(len(jack) - 1), v


def axis(p, m1, m2):
    return (p / YEAR) ** (2 / 3) * m2 / (m1 + m2) ** (2 / 3)


def phot(i, m):
    grid = np.array(DATA["models"][IDS[i]])
    return np.interp(m, grid[:, 1], grid[:, 3])


def reduced(x, y):
    return y - x @ np.linalg.lstsq(x, y, rcond=None)[0]


class Orbit:
    def __init__(self, i, d=None, kind="color", rv=None, period=None):
        self.i = i
        d = self.d = readings(i) if d is None else d
        self.p = period or PERIODS[i]
        self.rv = velocity(i)[0][:2] if rv is None else rv
        a = design(d, self.p)
        self.y = d.al.to_numpy() - (perspective(d) if i == 0 and kind != "nop" else 0.0)
        n = a[:, :4]
        if kind in ("color", "robust", "gate", "nop", "slope"):
            n = np.c_[n, d.correction]
        if kind == "gate":
            n = np.c_[
                n, pd.get_dummies(d.gate, drop_first=True, dtype=float).values, d.fov
            ]
        if kind == "fov":
            n = np.c_[n, 2 * d.fov - 1]
        if kind == "slope":
            n = np.c_[n, d.color, 2 * d.fov - 1]
        self.nuis = n
        self.full = np.c_[a, n[:, 4:]]
        self.b = np.linalg.lstsq(self.full, self.y, rcond=None)[0]
        self.r = self.y - self.full @ self.b
        self.std = max(0.2, np.sqrt(self.r @ self.r / (len(d) - len(self.b))))
        noorb = reduced(np.c_[n, a[:, 4]], self.y)
        self.single = np.linalg.lstsq(np.c_[n, a[:, 4]], self.y, rcond=None)[0][-1]
        self.gain = (noorb @ noorb - self.r @ self.r) / self.std**2
        if kind == "robust":
            w = np.minimum(1.0, 0.08 / np.maximum(1e-10, np.abs(self.r))) ** 0.5
        else:
            w = np.ones(len(d))
        # Profile out position and proper motion. Fit parallax jointly, also
        # inside the orbital scale. Work in an orthogonal five-column basis.
        u, v = np.linalg.qr(reduced(n * w[:, None], a[:, 4:] * w[:, None]))
        self.proj = v
        self.obs = u.T @ (self.y * w)
        self.free = stats(self.b)
        self.free[3] = min(self.free[3], 180 - self.free[3])
        self.free[4] = mass(
            self.free[0] / self.free[2] * (P / self.p) ** (2 / 3), PRIMARY[i]
        )
        self.free[5] *= P / self.p

    def profile(self, m, primary=None, light=None, scale=1.0, shape=False):
        # For each test mass and both orbit senses optimize node by a
        # coarse circle plus Newton refinement, analytically fitting parallax.
        i = self.i
        k, t = self.rv
        m1 = PRIMARY[i] if primary is None else primary
        m = np.atleast_1d(m).astype(float)
        a = axis(self.p, m1, m)
        si = k * self.p * DAY / (2 * np.pi * AU * a)
        ok = si < 1
        ci = np.sqrt(np.clip(1 - si**2, 0, 1))
        beta = phot(i, m) if light is None else light
        amp = a * scale * (1 - beta * (1 + m1 / m))
        c, s = np.cos(t * 2 * np.pi), np.sin(t * 2 * np.pi)
        # phase zero gives maximum positive RV along a line of nodes.
        # e,n are unit vectors for the two possible node basis vectors.
        z = np.r_[ci, -ci][:, None]
        ca = np.array([c, 0, s, 0]) + z * np.array([0, -s, 0, c])
        sa = np.array([0, c, 0, s]) + z * np.array([s, 0, -c, 0])
        e = ca @ self.proj[:, 1:].T
        n = sa @ self.proj[:, 1:].T
        v = self.proj[:, 0]
        if shape:
            # Fit independent angular scale, while retaining parallax.
            y = self.obs - v * (v @ self.obs) / (v @ v)
            e -= np.outer(e @ v, v) / (v @ v)
            n -= np.outer(n @ v, v) / (v @ v)
            v = np.zeros_like(v)
        else:
            y = self.obs
            e *= np.tile(amp, 2)[:, None]
            n *= np.tile(amp, 2)[:, None]

        # Fit by normalized projection; derivative in theta. Inspect full
        # circle to guard against the stationary point 180 degrees away.
        def evaluate(th):
            x = np.cos(th)[..., None]
            l = np.sin(th)[..., None]
            w = x * e + l * n
            b = v + w
            f = -l * e + x * n
            dot = lambda a, b: np.sum(a * b, axis=-1)
            norm = dot(b, b)
            h = dot(b, y) / norm
            r = y - h[..., None] * b
            df = dot(f, r)
            dh = (df - h * dot(b, f)) / norm
            dd = -dot(w, r) - dot(f, b) * dh - h * dot(f, f)
            return dot(r, r), df / dd, h

        angle = np.arange(12)[:, None] * 2 * np.pi / 12
        val = evaluate(angle)[0]
        th = angle[np.argmin(val, axis=0), 0]
        for _ in range(5):
            th -= np.clip(evaluate(th)[1], -0.3, 0.3)
        cost, _, plx = evaluate(th)
        if shape:
            th = th + np.pi * (plx < 0)
        idx = np.argmin(cost.reshape(2, -1), axis=0) * len(m) + np.arange(len(m))
        node = np.mod(th[idx], 2 * np.pi)
        coeff = ca[idx] * np.cos(node[:, None]) + sa[idx] * np.sin(node[:, None])
        size = np.abs(plx[idx]) if shape else amp * plx[idx]
        signed = z[idx, 0]
        return dict(
            m=m,
            cost=np.where(ok, cost[idx], np.inf),
            cos=signed,
            tilt=np.degrees(np.arccos(ci)),
            node=node,
            size=size,
            coef=coeff * size[:, None],
        )

    def best(self, grid=None, **kw):
        grid = np.arange(0.30, 1.451, 0.002) if grid is None else grid
        z = self.profile(grid, **kw)
        j = np.argmin(z["cost"])
        return {k: v[j] for k, v in z.items()}


def interval(z, sigma=0.2, cut=1.0):
    keep = z["cost"] <= z["cost"].min() + cut * sigma**2
    return z["m"][keep][[0, -1]]


if __name__ == "__main__":
    for i in range(4):
        o = Orbit(i)
        print(
            NAMES[i],
            len(o.d),
            "free",
            o.free.round(4),
            "rv",
            o.rv,
            "gain",
            round(o.gain, 2),
        )
        for key, kw in [
            ("corrected", {}),
            ("dark", dict(light=0)),
            ("shape", dict(shape=True)),
            ("82%", dict(scale=0.82)),
        ]:
            z = o.profile(np.arange(0.30, 1.501, 0.001), **kw)
            j = z["cost"].argmin()
            print(
                key,
                round(z["m"][j], 4),
                round(z["tilt"][j], 2),
                round(z["size"][j], 3),
                interval(z),
                interval(z, 0.2, 3.841),
                round(z["cost"][j] / 0.04, 2),
                "delta",
                round(
                    (o.profile([RIVAL[i]], **kw)["cost"][0] - z["cost"][j]) / 0.04, 3
                ),
            )
