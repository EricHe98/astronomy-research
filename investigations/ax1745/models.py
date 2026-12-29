"""Out-of-epoch predictions and physical scale checks."""

import numpy as np
import pandas as pd
from clocks import DAY, P, D, DUR, T0, pred, contacts, history, ROOT


def moments(stem):
    out = pd.DataFrame(contacts(stem))
    if stem == "nustar":
        d = pd.read_csv(ROOT / "intervals.csv", dtype={"obsid": str})
        d = d[(d.mid >= 36) & (d.left >= 180) & (d.right >= 180)]
        assert (d.groupby(["obsid", "cycle"]).size() == 2).all()
        key = d[d.cam == "A"][["obsid", "cycle"]]
        out = key.merge(out, how="left", validate="one_to_one", on=["obsid", "cycle"])
        assert out.accepted.notna().all()
    return out.sort_values("cycle")


def sample(which):
    tabs = [moments(k) for k in which]
    d = pd.concat(tabs, ignore_index=True)
    d = d[d.accepted].sort_values("cycle").copy()
    assert d.cycle.is_unique
    d["mjd"] = T0 + (pred(d.cycle) + d.lag) / DAY
    d["sigma"] = np.maximum(5, np.maximum(d.width / 4, abs(d.core - d.lag)))
    return d


def col(a):
    return np.asarray(a, float)


def cov(mjd, sig, season=15.0, common=0):
    # Jan-Jun, Jul-Dec. The entire new outburst also shares an offset.
    y = pd.to_datetime(col(mjd) - 40587, unit="D")
    block = 2 * y.year.to_numpy() + (y.month.to_numpy() >= 7)
    return (
        np.diag(col(sig) ** 2)
        + season**2 * (block[:, None] == block[None, :])
        + common**2
    )


def X(n):
    n = col(n)
    return np.column_stack([np.ones_like(n), n / 1.0e4])


def linfit(x, y, C):
    info = x.T @ np.linalg.inv(C)
    b = np.linalg.solve(info @ x, info)
    value = b @ y
    return value, b @ C @ b.T, b


def cost(v, c):
    return v @ np.linalg.solve(c, v)


def curve(n):
    return 0.5 * P * D * col(n) ** 2


def historical(xmm=False, extra=0):
    h = history().iloc[int(xmm) :]
    x = X(h.cycle)
    y = (col(h.egress) - T0) * DAY - col(h.cycle) * P
    w = np.diag(col(h.error_s) ** 2 + extra**2)
    beta, _, A = linfit(x, y, w)
    return beta, A, h


def forecast(n, kind="all", extra=0, floor=15):
    # Residual of each fixed forecast relative to Ponti's quadratic.
    x = X(n)
    if kind == "tangent":
        return -curve(n), np.zeros((len(x), len(x)))
    beta, A, h = historical(kind == "xmm", extra)
    prop = x @ A
    return x @ beta - curve(n), prop @ cov(h.egress, h.error_s, floor) @ prop.T


def published(n):
    # Correlation unknown. Sum quoted marginal timing scales linearly,
    # fully shared over these nearby positive-N predictions.
    s = 0.00005 * DAY + 0.0006 * abs(col(n)) + 0.5 * P * 2.7e-12 * col(n) ** 2
    return np.outer(s, s)


def compare(d, floor=15):
    y = col(d.lag)
    n = col(d.cycle)
    c = cov(d.mjd, d.sigma, floor, floor) + published(n)
    out = {}
    for kind, extra in [
        ("all", 0),
        ("all", 15),
        ("xmm", 0),
        ("xmm", 15),
        ("tangent", 0),
    ]:
        f, s = forecast(n, kind, extra, floor)
        # Compare both clocks in the same metric, allowing errors of both.
        W = c + s
        out[kind + str(extra)] = [
            cost(y, W),
            cost(y - f, W),
            cost(y - f, W) - cost(y, W),
        ]
    return pd.DataFrame(out, index=["curve", "straight", "difference"]).T


def local(d, scale=15):
    n = col(d.cycle)
    z = n - n.mean()
    x = np.column_stack([np.ones(len(n)), z])
    c = cov(d.mjd, d.sigma, scale, scale)
    # Fit elapsed time relative to the 2015 tangent, avoiding large numbers.
    y = col(d.lag) + curve(n)
    b, V, _ = linfit(x, y, c)
    return np.array(
        [
            P + b[1],
            np.sqrt(V[1, 1]),
            1000 * (b[1] - P * D * n.mean()),
            cost(y - x @ b, c),
            cost(col(d.lag), c),
        ]
    )


def rivals(d, scale=15):
    # A change in period at an unknown time in the gap. Keep the
    # pre-gap clock as published. Also test a season-independent offset.
    n = col(d.cycle)
    y = col(d.lag)
    c = cov(d.mjd, d.sigma, scale, scale) + published(n)
    out = []
    for label, g in [
        ("constant lag", None),
        ("jump at N=0", 0),
        ("jump at N=4500", 4500),
        ("jump at N=8200", 8200),
    ]:
        x = np.ones((len(y), 1)) if g is None else (n - g)[:, None] / 1000.0
        b, V, _ = linfit(x, y, c)
        out.append((label, b[0], np.sqrt(V[0, 0]), cost(y - x @ b, c)))
    return pd.DataFrame(out, columns=["model", "seconds_or_ms", "err", "cost"])


def physical(delay):
    # 1.4 Msun, 0.4--0.8 Msun, initially circular orbit.
    rows = []
    for donor in [0.4, 0.8]:
        m = 1.4 + donor
        GMsun = 1.3271244e20
        a = (GMsun * m * (P / (2 * np.pi)) ** 2) ** (1 / 3)
        v = 2 * np.pi * a / P / 1000
        chirp = (1.4 * donor) ** 0.6 / m**0.2
        pgr = (
            -192 * np.pi / 5 * (2 * np.pi * GMsun * chirp / 299792458**3 / P) ** (5 / 3)
        )
        rows.append([a / 6.957e8, v, abs(delay) * v, pgr])
    return np.array(rows)


def audit_epochs(d):
    # Equal contact weight for the registered two-window comparison.
    x = d[d.accepted].copy()
    x["mjd"] = T0 + (pred(x.cycle) + x.lag) / DAY
    x["date"] = pd.to_datetime(x.mjd - 40587, unit="D")
    x["season"] = x.date.dt.year * 10 + 1 + (x.date.dt.month >= 7)
    x["duration"] = np.where(x.ing_ok, DUR + x.lag - x.ingress, np.nan)
    return x


def endpoints(x):
    x = x[x.accepted].copy()
    x["date"] = pd.to_datetime(T0 - 40587 + pred(x.cycle) / DAY, unit="D")
    return (
        x[x.date.between("2024-03-01", "2024-05-01")],
        x[x.date.between("2025-08-01", "2025-11-01")],
    )


def shift(x):
    a, b = endpoints(x)
    return [a.lag.median(), b.lag.median(), b.lag.median() - a.lag.median()]


def effect(d):
    # Modern apparent period. Also report ranges deleting whole observations
    # and whole seasons. No replicate detector cameras added.
    x = d.copy()
    dt = pd.to_datetime(x.mjd - 40587, unit="D")
    x["season"] = 2 * dt.dt.year + (dt.dt.month >= 7)
    for field in ["obsid", "season"]:
        results = []
        for k in x[field].unique():
            z = x[x[field] != k]
            if z.season.nunique() >= 2:
                results.append(local(z)[0])
        if results:
            print("Drop " + field, min(results), max(results))


def predict_new(x, new):
    # A straight clock trained only on the ten modern pn contacts, compared
    # against NuSTAR data. Retrospective, same source-state shifts possible.
    k = col(x.cycle)
    n = col(new.cycle)
    c = cov(x.mjd, x.sigma, 15, 15)
    b, v, _ = linfit(X(k), col(x.lag) + curve(k), c)
    estimate = X(n) @ b - curve(n)
    return col(new.lag) - estimate


def merged_fit(d, scale=15, xmm=False):
    h = history().iloc[int(xmm) :]
    k = np.r_[col(h.cycle), col(d.cycle)]
    elapsed = np.r_[(col(h.egress) - T0) * DAY, col(d.lag) + pred(col(d.cycle))]
    x = np.column_stack([X(k), (k / 1e4) ** 2])
    C = cov(T0 + elapsed / DAY, np.r_[col(h.error_s), col(d.sigma)], scale)
    group = col(d.cycle) > 8000
    C[len(h) :, len(h) :] += scale**2 * (group[:, None] == group[None, :])
    y = elapsed - P * k
    beta, V, _ = linfit(x, y, C)
    v = 2 / (P * 1e8)
    residual = y - x @ beta
    return np.array(
        [
            beta[-1] * v,
            np.sqrt(V[-1, -1]) * v,
            cost(residual, C),
            np.ptp(residual[len(h) :]),
        ]
    )


def binned(d, half=True):
    # Limit leverage of dense visits. No within-season relative timing information.
    x = audit_epochs(d)
    if not half:
        x["season"] = x.season // 10
    med = x.groupby("season")[["cycle", "lag", "mjd"]].median().reset_index()
    # Keep the largest individual timing allowance in the whole bin.
    med["sigma"] = x.groupby("season").sigma.max().to_numpy()
    return med


def limb(d):
    x = d[d.ing_ok].copy()
    x["lag"] = x.ingress
    return x
