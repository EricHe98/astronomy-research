"""Blind period benchmark and independent time-system test with published orbits."""

import json

import numpy as np
from obtain import C, ps, ztf

# Burdge et al. 2019 table 3, Brown et al. 2026 table 2, Shaw et al. 2025.
# The reference phase is arbitrary. Only the rate and period propagate.
EPH = {
    "J0533": (58144.596848, 1233.97298, -3.94),
    "J0651": (57752.875617, 765.2048862, -9.20),
    "J1539": (59341.97656626, 0.0048008034992 * 86400, -23.6812),
}


def early(d, strict=True, ap=False):
    flux, err = ("apFlux", "apFluxErr") if ap else ("psfFlux", "psfFluxErr")
    keep = (d[flux] > 0) & (d[err] > 0) & (d.sep < 0.6) & d.filterID.between(1, 5) & (d.expTime > 0)
    if strict:
        keep &= (d.psfQf >= 0.90) & (d.psfQfPerfect >= 0.85)
    a = d[keep].sort_values("psfQfPerfect", ascending=False).drop_duplicates("obsTime")
    a = a[a.groupby("filterID").filterID.transform("size") >= 3].sort_values("t").copy()
    a["night"] = np.floor(a.utc - 0.8).astype(int)
    a["season"] = np.floor((a.utc - 55000) / 365.25).astype(int)
    ref = a.groupby("filterID")[flux].transform("median")
    a["y"] = a[flux] / ref - 1
    a["s"] = np.hypot(a[err] / ref, 0.025)
    return a


def center(y, s, g):
    v = np.array(y, dtype=float)
    for u in np.unique(g):
        j = g == u
        v[..., j] -= np.average(v[..., j], axis=-1, weights=s[j] ** -2)[..., None]
    return v


def compare(d, p):
    s = d.s.to_numpy()
    g = d.filterID.to_numpy()
    f = center(d.y, s, g) / s
    h = center(p, s, g) / s
    power = (h * h).sum(axis=-1)
    return (f * h).sum(axis=-1) / np.sqrt(power)


def basis(t, dt, eph, harm):
    t0, p, q = eph
    n = (t - t0) * 86400 / p
    ph = (n - 0.5 * q * 1e-12 * n * n)[..., None]
    j = np.arange(1, harm + 1)
    arg = 2 * np.pi * ph * j
    smear = np.sinc(j * dt[..., None] / p)
    return np.concatenate([np.cos(arg) * smear, np.sin(arg) * smear], axis=-1)


def control(k, modes, b=None, data=None):
    e = EPH[k]
    if b is None:
        b = ztf(k)
    b = b[b.clean]
    t = b.t.to_numpy()
    p = e[1] + (np.mean(t) - e[0]) * 86400 * e[2] * 1.0e-12
    sep = min(abs(86400 / f - j * 86400 / p) * np.ptp(t) for f, _ in modes for j in [1, 2])
    ref = b.groupby("oid").mag.transform("median").to_numpy()
    y = 10 ** (-0.4 * (b.mag.to_numpy() - ref)) - 1
    sigma = np.hypot(0.02, b.magerr.to_numpy())
    n = 3 if k == "J0533" else 6
    A = basis(t, b.exptime.to_numpy(), e, n)
    X = np.column_stack([A, b.oid.to_numpy()[:, None] == np.unique(b.oid)])
    c = np.linalg.lstsq(X / sigma[:, None], y / sigma, rcond=None)[0][: 2 * n]
    d = early(ps(k) if data is None else data)
    rng = np.random.default_rng(5911)
    g = np.unique(d.night.to_numpy(), return_inverse=True)[1]
    shifts = rng.random((4096, g.max() + 1))[:, g] * e[1]
    ts = d.t.to_numpy()

    def score(delta):
        return compare(d, basis(ts + delta / 86400, d.expTime.to_numpy(), e, n) @ c)

    nominal = score(0.0)
    null = score(shifts)
    offsets = np.arange(-75, 76)
    curve = score(offsets[:, None])
    return dict(
        n=int(len(d)),
        nights=int(g.max() + 1),
        cycles=float(sep),
        z=float(nominal),
        null=int((null >= nominal).sum()),
        offset=int(offsets[curve.argmax()]),
        plus35=float(score(35.0)),
        minus35=float(score(-35.0)),
    )


if __name__ == "__main__":
    periods = json.loads((C / "periods.json").read_text())
    out = {k: control(k, v) for k, v in periods.items()}
    print(json.dumps(out, indent=2))
    (C / "controls.json").write_text(json.dumps(out))
