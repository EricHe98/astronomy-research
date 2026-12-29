"""Cache-free replay from HST cutouts, Gaia CCDs, control blocks and MPC astrometry."""

from bundle import ROOT, unpack, plan, restore
from stats617 import (
    rivals,
    L,
    LOW,
    EQUAL,
    trial,
    fit,
    delete,
    groups,
    benchmark,
)
from dynamics import propagate, sky
import scans, hubble, earth
import numpy as np, ast, hashlib


def inputs(p):
    meta, obs = unpack(p["meta"]), unpack(p["obs"])
    z = scans.transits((meta, obs), 617)
    z[["east", "north"]] = p["xy"]
    angle = np.deg2rad(z.position_angle_scan)
    z["x"] = z.east * np.sin(angle) + z.north * np.cos(angle)
    z["sep"] = np.hypot(z.east, z.north)
    return (
        z,
        np.array(ast.literal_eval(meta.h_state_vector.iloc[0])),
        meta.epoch_state_vector.iloc[0],
    )


def calibration(p, state, t0):
    ctrl = unpack(p["ctrl"])
    benchmark(unpack(p["orcus"]), p["brown"])
    assert len(ctrl) == 2187 and ctrl.mp.nunique() == 33
    z = plan(unpack(p["obs"]))
    a, b = p["planning"]
    ra, dec, dist = a.T[:3]
    pa = np.radians(z.pa.values)
    along = np.array([np.sin(pa), np.cos(pa)]).T
    _, phi = propagate(state, z.t.values - t0 - dist * 0.0057755)
    D = (sky(ra, dec) @ phi) / dist[:, None, None]
    D[:, :, 3:] /= 365.25
    D = np.einsum("ni,nij->nj", along, D)
    for name, angle in [("historical projection error", ra), ("corrected", dec)]:
        x = (b[:, :2] - a[:, :2]) * 3.6e6
        x[:, 0] *= np.cos(np.deg2rad(angle))
        xp = (x * along).sum(1)
        m = (z.n.values >= 3) & (abs(xp) <= 80)
        print(name, sum(m))
        counts = trial(z.t.values[m] + 2455197.5, xp[m], D[m], ctrl)
        print("Wrong choices", counts)
    np.testing.assert_array_equal(counts, [0, 0, 10, 671])
    return ctrl


def gaia(z):
    assert (len(z), z.total.sum(), z.n.sum(), sum(z.n > 0), sum(z.n >= 3)) == (
        42,
        261,
        176,
        37,
        29,
    )
    good = z[z.n >= 3]
    a = good[good.x.abs() <= 80]
    assert len(a) == 26 and len(np.unique(groups(a.jd.values))) == 14
    print(
        "Gaia b, formal, residual scale, leverage, RSS free/low/equal/zero, jackknife, range"
    )
    for cut in (60, 80, 95, 200):
        q = good[good.x.abs() <= cut]
        for width in (np.inf, 90, 55, 45):
            s = delete(q, groups(q.jd.values), w=width)
            print(cut, len(q), width, s.round(5))
            if cut < 100 and np.isinf(width):
                assert s[5] > s[6]
    pri = delete(a, groups(a.jd.values))
    np.testing.assert_allclose(pri[[0, 8]], [0.43951, 0.016], atol=0.00003)
    np.testing.assert_allclose(pri[4:8], [50.032, 2264.768, 50.127, 50.961], atol=0.01)
    for name, block in [
        ("year", (a.jd - 2457300) // 365.25),
        ("direction", a.position_angle_scan % 180 // 45),
        ("side", a.x > 0),
    ]:
        print(name, delete(a, np.array(block))[-3:].round(5))
    for q, kind in [(a[a.count_kept >= 3], "kept"), (a[a.sep > 60], "res")]:
        print(
            "accepted only" if kind == "kept" else "outside conjunction",
            len(q),
            delete(q, groups(q.jd.values), use=kind).round(4),
        )
    for l in [0.40, 0.49]:
        print(
            "light",
            l,
            "linear / narrow",
            fit(a, l=l).round(3),
            fit(a, l=l, w=45).round(3),
        )
    print(
        "reversed relative orbit, low vs equal RSS", fit(a.assign(x=-a.x))[5:7].round(4)
    )
    print("Gaia gain on day scale", (pri[5] - pri[6]) / (pri[3] * pri[8]) ** 2)
    return a


def verify():
    for f, sha in HASHES.items():
        content = (ROOT / f).read_bytes()
        if f.endswith(".csv"):
            content = content.replace(b"\r\n", b"\n")
        assert hashlib.sha256(content).hexdigest() == sha, f
    p = np.load(ROOT / "evidence.npz")
    out, l = hubble.summarize(p)
    hubble.wings(p, out)
    assert abs(l - L) < 0.001 and sum(out[:, 1] >= 3) == 36
    z, state, t0 = inputs(p)
    ctrl = calibration(p, state, t0)
    a = gaia(z)
    rivals(z)
    r = restore(ROOT / "positions.csv.gz")
    n = earth.nights(r)
    assert not r.obsid.duplicated().any()
    assert (len(r), len(n), sum(n.length >= 5), n.n[n.length >= 5].sum()) == (
        4055,
        1029,
        993,
        3925,
    )
    earth.run(n)
    s = earth.rmsfits(n, True)
    np.testing.assert_allclose(s[[0, 1, 3]], [0.02679, 0.01170, 0.0131], atol=0.0001)
    assert abs(s[2] - 280.15) < 0.03
    print("Ground gain at .021 scale", s[2] * (s[1] / 0.021) ** 2)
    earth.explore(n)
    earth.cadence(r, n)
    assert abs(earth.adversary(r, n) - 86.79) < 0.05
    q = earth.pairs(n)
    assert abs(q[0] - 0.00416) < 0.00005
    k = earth.pairtest(n)
    assert np.abs(k).sum() < 1.002
    earth.rotate(n)
    earth.slow(n, state, t0)
    earth.flips(n)
    assert earth.simultaneous(n, a, ctrl) <= 0.01
    t = earth.estimate(earth.comb(n, weight="mad", show=False))
    np.testing.assert_allclose(t[[0, 2]], [0.04225756, 336.3338], rtol=1e-5)
    scale = np.ceil(max(*s[[1, 3, 6, 9]], *t[[1, 3, 6, 9]]) * 1000) / 1000
    assert scale == 0.021
    print(
        "Conditional ground stress bounds",
        0.40 - t[0] - 2 * scale,
        0.49 - s[0] + 2 * scale,
    )
    for b in [LOW, EQUAL, L - s[0]]:
        mass = 1.424e18 * np.array([1 - b, b])
        rho = mass / (np.pi / 6 * (np.array([113, 104]) * 1000.0) ** 3)
        print(
            "b, masses (kg), densities (kg/m3), position shift (km)",
            round(b, 4),
            mass,
            rho.round(1),
            round((b - LOW) * 688.5, 1),
        )
    print(
        "PASS | Hubble light split, Gaia controls, fixed forecasts and 993 ground site-nights"
    )


HASHES = {
    "frames.csv": "d8b282ab04ec5f03de9f445337f71af670ab569bc535e5e32d2e0b918a1705e2",
    "positions.csv.gz": "231352dc3952f061ed674cde14bf6670763b3ddc9097005aadf4c76cfaf45807",
    "evidence.npz": "4f295efa3b46dca9b4b00f085de8da05064eeeb7aed432ac5bec65b9fbf803c0",
}
if __name__ == "__main__":
    verify()
