"""Circular dark-companion test in the plane of the sky."""

from sky import read, scan, phi, plate, noise
from timing import EPH, DAY
import numpy as np

IDS = {"DE": "1550299304833675392", "RR": "4788741548375134336"}


def properties(star):
    return (
        (11.22 * 365.25, 28.08, 32.764)
        if star == "DE"
        else (2 * np.pi * EPH["RR"][1] / 3.16e-4, DAY * 10**-3.78, 47.153)
    )


def fit(d, star, floor=0.15, extra=False, period=None, ep=None):
    # Fit the luminous inner orbit as four free coefficients. Position,
    # proper motion and parallax are free on every trial.
    p, K, plx = properties(star)
    if period is not None:
        p = period
    x = phi(d)
    t = d.mjd.values - 56999.5
    a = 2 * np.pi * (t - EPH[star][0]) / EPH[star][1]

    def sky(w):
        return np.c_[np.cos(w)[:, None] * x, np.sin(w)[:, None] * x]

    b = np.c_[plate(d), sky(a)]
    if extra:
        b = np.c_[
            b,
            sky(2 * a),
            d.color.fillna(0).values,
            d.gate.fillna(0).values,
            np.ones(len(d)),
        ]
    sigma = noise(d, floor)
    y = d.al.values / sigma
    M = b / sigma[:, None]
    fit = np.linalg.lstsq(M, y, rcond=None)[0]
    r = y - M @ fit
    f = sky(2 * np.pi * (t - 2000) / p) / sigma[:, None]
    g = f - M @ np.linalg.lstsq(M, f, rcond=None)[0]
    u, sv, vt = np.linalg.svd(g, full_matrices=False)
    z = u.T @ r
    co = vt.T @ (z / sv)

    # Any phase and any inclination: unconstrained largest singular value
    # of the sky ellipse must reach at least c K parallax. Weyl's inequality
    # bounds the cost even for any four-coefficient ellipse that large.
    def major(v):
        return np.linalg.svd(v.reshape(-1, 2, 2), compute_uv=False)[:, 0]

    ct = major(co)[0]
    axis = K * plx / 499.004784
    lower = (max(0, axis - ct) * sv[-1]) ** 2
    # Project edge-on signals across all sampled nodes and phases into the
    # residual series. Arbitrary phase and node, no fitted pilot directions.
    ang = np.arange(16) * np.pi / 16
    a1, a2 = np.meshgrid(ang, 2 * ang)
    vec = lambda a: np.stack([np.cos(a), np.sin(a)], axis=-1)
    signals = (vec(a1)[..., None] * vec(a2)[..., None, :]).reshape(-1, 4) * axis
    injected = major(co[None, :] + signals)
    if ep is not None:
        from contrasts import bend

        trial = 2 * np.pi * (EPH[star][0] + ep * EPH[star][1] - 2000) / p
        h = bend(ep) @ np.c_[np.cos(trial), np.sin(trial)]
        J = np.array([-h[1], h[0]])
        D = np.kron(J[None, :], np.eye(2)) * 499.004784 / plx
        v = D @ co
        cov = D @ (vt.T / sv)
        sd = np.linalg.svd(cov, compute_uv=False)[0]
        return np.linalg.norm(v), sd, np.linalg.norm(h), v
    return dict(
        n=len(d),
        chi=r @ r,
        scatter=np.std(r * sigma),
        plx=fit[4],
        inner=major(fit[5:9])[0],
        axis=axis,
        fitted=ct,
        floor=lower,
        score=z @ z,
        rescale=1 / sv[-1],
        hit=int(np.sum(injected >= axis / 2)),
        inj=np.percentile(injected, [0, 5, 50]),
        flags=d.blend.sum(),
    )


def audit(star):
    for mode, s, extra in [
        ("agis_al", 0.15, False),
        ("al", 0.15, False),
        ("agis_al", 0.30, True),
    ]:
        df = read(star, mode)
        main = df[df.source_id == IDS[star]]
        result = fit(main, star, s, extra)
        print(
            star,
            mode,
            s,
            {
                k: float(np.round(v, 4)) if np.isscalar(v) else v.round(3)
                for k, v in result.items()
            },
        )
        if s == 0.15 and mode == "agis_al":
            controls = [
                fit(d, star, s)
                for k, d in df.groupby("source_id")
                if k != IDS[star] and len(d) > 15
            ]
            print("field", len(controls))
            for k in ["fitted", "score", "scatter", "floor"]:
                print(
                    k,
                    np.round(
                        np.percentile(
                            [v[k] for v in controls], [0, 50, 90, 100], axis=0
                        ),
                        3,
                    ),
                )
            keys = [v["hit"] for v in controls]
            print(
                "field no injection, injected axes exceed half nominal",
                sum(v["fitted"] >= result["axis"] / 2 for v in controls),
                sum(keys),
                len(keys) * 256,
            )
            assert len(controls) == 20
            assert sum(keys) == (5112 if star == "DE" else 5105)
            assert sum(v["fitted"] >= result["axis"] / 2 for v in controls) == (
                2 if star == "DE" else 8
            )
            np.testing.assert_allclose(
                [result["n"], result["inner"], result["fitted"]],
                [117, 0.1552, 0.2836] if star == "DE" else [68, 0.1473, 2.510],
                atol=0.001,
            )
            assert abs(result["plx"] - properties(star)[2]) < 0.05


if __name__ == "__main__":
    for star in IDS:
        audit(star)


def geometry(star, ep):
    # Error from leaving out successive six-month groups, respecting the
    # common scan orientation. Retain the larger of this and the fitted scale.
    d = read(star, "agis_al")
    target = d[d.source_id == IDS[star]]
    p, K, plx = properties(star)
    v, s, g, _ = fit(target, star, ep=ep)
    block = np.floor((target.mjd.values - 56800) / 182.625)
    draws = np.array(
        [fit(target[block != i], star, ep=ep)[3] for i in np.unique(block)]
    )
    jack = np.sqrt(
        np.linalg.eigvalsh(np.cov(draws.T, bias=True))[-1] * (len(draws) - 1)
    )
    print(
        "projected period change, working, block, stress (ms)",
        np.round([v, s, jack, *fit(target, star, 0.30, True, ep=ep)[:2]], 3),
    )
    for yr in ([23.1] if star == "DE" else [11.9, 16.4, 39.0]):
        amp, sd, h, _ = fit(target, star, period=yr * 365.25, ep=ep)
        print(
            "other period (yr), projected (ms), formal scale (ms), ms/s",
            np.round([yr, amp, sd, h], 4),
        )
    return v, max(s, jack)
