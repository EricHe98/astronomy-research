"""Replay the field search and the conditional dynamics without an archive cache."""

import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close

import native
import peaks as pk
from dynamics import ARC, AU, EARLY, LATE, B, Orbit, date, day, predict, prior
from models import BRANCHES, Analysis, nightly

CHECKS = [date("2027-01-21"), date("2028-04-15")]
B_RANGE = (date("2010-01-01"), date("2015-03-01"))
FRAMES = json.loads(Path("frames.json").read_text(encoding="utf8"))


def epoch(k):
    return np.mean([m["mjd"] for m in FRAMES[k]])


def fixed(o, k):
    p = o.matrix([epoch(k)])[0]
    return [predict(o, p, d) for d in (B, EARLY, LATE)]


def fields(o):
    seen = set()
    for key, count, total, npass, recovered in zip(
        pk.PREFIX,
        [24, 20, 28, 14],
        [9, 10, 7, 27],
        [6, 3, 1, 1],
        [[71, 71], [70, 30], [43, 3, 47, 3], []],
    ):
        assert len(FRAMES[key]) == count
        for r in FRAMES[key]:
            assert r["root"] not in seen and all(len(d) == 64 for d in r["sha256"])
            seen.add(r["root"])
        v = pk.load(key)
        q = pk.search(v, 12.1 if key == "july" else 10)
        b, *ds = fixed(o, key)
        matches, bg = pk.associations(q, b, ds)
        print(
            key,
            "fixed",
            np.round([b, *ds], 4),
            "matches and rotations",
            len(matches),
            bg,
        )
        print("E N score norbits amp rms x y individual scores")
        print(q.round(4))
        assert (len(q), sum(map(pk.accept, q)), bg) == (total, npass, 0)
        if key in ("2015", "2018"):
            assert len(matches) == 2
            _, inner, outer = matches[0]
            baseline = nightly(prior())
            ref = baseline[np.argmin(abs(baseline[:, 0] - epoch(key))), 1:3]
            miss = np.linalg.norm(outer[:2] - inner[:2] - ref)
            print("benchmark error", miss)
            assert miss < 0.017
        else:
            assert not matches
        counts = []
        for d in ds[: len(recovered) // 2]:
            for f in (1.0, 0.5):
                u = pk.trials(v, b, d, f)
                counts.append(len(u))
                print(
                    "injected",
                    f,
                    len(u),
                    "median miss",
                    np.median(np.linalg.norm(u, axis=1)),
                )
        assert counts == recovered
        if key == "may":
            # Retrospective. Exclude edge detections seen on only one orbit.
            sel = q[np.isfinite(q[:, 8:]).sum(1) >= 2][:2]
            close(sel[:, :2], [[-7.737, -1.828], [-8.561, -2.022]], atol=0.001)
            print(
                "centers, relative peak heights",
                sel[:, 4] / pk.gaussian(v[0], pk.N, pk.N)[2],
            )
            print(
                "miss B, early, late",
                np.linalg.norm(sel[0, :2] - b),
                [np.linalg.norm(np.diff(sel[:, :2], axis=0)[0] - d) for d in ds],
            )
            ratios = sel[:, 4] / pk.gaussian(v[0], pk.N, pk.N)[2]
            print("Retrospective trials at measured contrasts", ratios)
            counts = [
                len(pk.trials(v, c, d, 1.0, ratios=ratios))
                for c, d in [
                    (b, ds[0]),
                    (b, ds[1]),
                    (sel[0, :2], sel[1, :2] - sel[0, :2]),
                ]
            ]
            print("published spacings and measured configuration", counts)
            assert counts == [13, 10, 8]
            may = v, sel
    return may


def pixels(o, pair):
    for k in ("may","july"):
        b, early, late = fixed(o,k)
        close(native.forecast_positions(k),[b,b+early,b+late],atol=.00051)
    a = native.data()
    print("edge margins", a["limits"][:28].min(0), a["limits"][28:].max(0))
    assert np.min(a["limits"][:28]) > 70 and np.max(a["limits"][28:]) < -10
    bad = [m["root"] for m, w in zip(FRAMES["may"], a["bad"]) if w]
    assert bad == ["if6w01r2q", "if6w01raq"]
    z = native.stack(a["maps"])
    bp = native.bright(z)
    close(bp[:, 2], [5.561, 5.549], atol=0.002)
    print("detector peaks", bp, "including all", native.bright(native.stack(a["all"])))
    b = fixed(o, "may")[0]
    by_angle = native.axis_test(z, b)
    print("by angle", by_angle.round(2))
    assert by_angle[0] > 5.5 and np.max(by_angle[1:]) < 3.4
    for inds, seeds, held, n, top in native.crosscheck(a):
        print("train orbits", inds, seeds.round(3), "other two", held, n, top)
        if inds == [0, 1]:
            close(held, [2.139, 2.210], atol=0.002)
            assert n == 56 and held.sum() > top
    good = ~a["bad"]
    print(
        "median primary width in pixels",
        np.median([m["shape"][0] for m in FRAMES["may"]]),
    )
    loc = []
    for p in pair[:, :2]:
        pts = np.array(
            [
                native.refine(a, p, good, w)
                for w in [0.026, 0.032, 0.04, 0.048, 0.064, 0.09]
            ]
        )
        print("width grid, east north amplitude robust gain formal E N", pts.round(4))
        loc.append(pts[2, :2])
        print("include both", native.refine(a, p, np.ones(len(good), bool)))
        for use in [
            a["idx"] == np.arange(4)[:, None],
            a["idx"] != np.arange(4)[:, None],
        ]:
            print(
                "single or omitted",
                np.array([native.refine(a, p, good & s) for s in use]).round(4),
            )
    close(loc, [[-7.746, -1.827], [-8.545, -2.019]], atol=0.002)
    for bad_too in (False, True):
        losses = native.shape_test(a, b, pair[:, :2], FRAMES["may"], bad_too)
        print(
            "Held-orbit excess Cauchy loss over compact pair. Include shifted frames",
            bad_too,
        )
        for label, values in losses.items():
            print(label, values.round(3), round(values.sum(), 3))
        close(
            [losses[k].sum() for k in ("sky", "trail", "inner", "outer", "broad")],
            [15.02, 15.79, 8.35, 6.67, 8.05]
            if bad_too
            else [16.08, 18.18, 8.90, 7.18, 10.23],
            atol=0.04,
        )
        for rival in ("inner", "outer", "trail", "broad"):
            assert np.array_equal(losses[rival] > 0, [True, True, False, True])
    return np.array(loc)


def points(images, pair, kind="pair", floor=0.01):
    table = prior()
    b, c = [pk.sample(images, x)[:, :2] for x in pair]
    if kind == "pair":
        old = nightly(table, 5, floor)
        delta, error, _ = pk.pair_error(images, *pair)
    else:
        f = 73**3 / (73**3 + 67**3) if kind == "mass" else 0
        table[:, 1:3] += f * table[:, 5:7]
        table[:, 3:5] = np.hypot(table[:, 3:5], f * table[:, 7:9])
        old = nightly(table, 1, floor)
        x = b + f * (c - b)
        delta = x[0]
        error = np.maximum(np.std(x[1:], axis=0, ddof=1), 0.02)
    assert len(old) == 8
    return np.vstack([old, np.r_[epoch("may"), delta, error]])


def score(o, obs, branch):
    t, x, y, sx, sy = obs[-1]
    cost, t0, _v, _st, est, cov = Analysis(o, obs[:-1]).solution(branch, [t])
    resid = [x, y] - est[0]
    chi = resid @ np.linalg.solve(cov[0] + np.diag([sx**2, sy**2]), resid)
    return chi, est[0], np.sqrt(np.diag(cov[0])), cost, t0


def dynamics(o, v, pair, loc):
    obs = points(v, pair)
    km = o.project(epoch("may"))[1] * AU / ARC / 1000
    d, e = obs[-1, 1:3], obs[-1, 3:]
    length = np.linalg.norm(d)
    print(
        "measurement",
        obs[-1],
        length,
        "projected km",
        length * km,
        km * np.linalg.norm(e * d) / length,
    )
    close(obs[-1, 1:], [-0.82473, -0.19465, 0.06354, 0.02009], atol=0.0001)
    offsets = pair[:, :2]
    ray = fixed(o, "may")[0]
    print("cross-trail distances", offsets @ [-ray[1], ray[0]] / np.linalg.norm(ray))
    scatter = np.cov(pk.pair_error(v, *pair)[2].T)
    for cov in (scatter, np.diag((2 * e) ** 2)):
        vals = []
        for span in BRANCHES:
            _, _, _, _, est, model = Analysis(o, obs[:-1]).solution(
                span, [epoch("may")]
            )
            err = d - est[0]
            vals.append(float(err @ np.linalg.solve(model[0] + cov, err)))
        print("stress", cov, vals)
    # Optimistic sensitivity treating four HST orbits as independent.
    optimistic=obs.copy()
    optimistic[-1,3:]/=2
    penalty=[score(o,optimistic,s)[0] for s in BRANCHES]
    close(penalty,[27.55,6.73],atol=.02)
    print("Half-scatter forecasts",penalty)
    pred = []
    for branch in BRANCHES:
        sc, est, err, early, t0 = score(o, obs, branch)
        print("earlier solution", day(t0), early, est, err, "prediction cost", sc)
        dropped = [score(o, np.delete(obs, j, axis=0), branch) for j in range(8)]
        print("date deletion", np.array([[w[0], w[1][0]] for w in dropped]).round(4))
        pred.append([sc] + [w[0] for w in dropped])
    close(np.array(pred)[:, 0], [9.569, 4.312], atol=0.01)
    print("differences", np.subtract(*pred))
    for label in ["pair", "inner", "mass"]:
        rows = points(v, pair, label)
        spans = BRANCHES if label == "pair" else [B_RANGE]
        print(label, rows[-1])
        for span in spans:
            old = Analysis(o, rows[:-1]).search(*span)[0]
            print("before May", old[0], day(old[1]))
            for force in [None, 3, 4]:
                m = Analysis(o, rows, force)
                chi, t, vel = m.search(*span)[0]
                print("joint", force, chi, day(t), vel)
                if label == "pair":
                    targets = [[13.55, 3.295, 3.865], [9.08, 3.054, 4.557]]
                    close(
                        chi,
                        targets[BRANCHES.index(span)][[None, 3, 4].index(force)],
                        atol=0.02,
                    )
                if force != 3 and label != "mass":
                    _, _, _, _, pos, cov = m.solution(span, CHECKS)
                    if label == "pair":
                        jan = [[2.346, 1.951], [1.781, 2.060]]
                        close(
                            -pos[0, 0],
                            jan[BRANCHES.index(span)][int(force == 4)],
                            atol=0.004,
                        )
                    print(
                        "prospective E N sigma_E N",
                        np.c_[pos, np.sqrt(cov.diagonal(axis1=1, axis2=2))].round(4),
                    )
            if label == "pair":
                conservative = points(v, pair, label, 0.02)
                precise = rows.copy()
                precise[-1, 1:3] = loc[1] - loc[0]
                for test in (conservative, precise):
                    print(
                        "20 mas early floor / native fit",
                        score(o, test, span)[0],
                        Analysis(o, test).search(*span)[0][0],
                    )
    print(
        "radiation at 1 au",
        3 * 1361 / (4 * 299792458 * 1600 * np.array([67, 73])) * 86400**2 / AU * 1e12,
    )
    # The alternate B solution in Table 4 starts from A. Superpose the
    # two first-order displacements. No inference about launch ordering.
    p = o.matrix([epoch("may")])[0]
    aa = (date("2011-06-15") + 0.62, np.array([-5.398, 6.39473, -1.3693]))
    ba = (date("2011-06-12") + 0.15, np.array([5.939, -5.2422, 1.309]))
    print("via A", predict(o, p, aa) + predict(o, p, ba))
    p = o.matrix([date("2014-08-26") + 0.4])[0]
    print("Keck epoch", [predict(o, p, m) for m in (B, EARLY, LATE)])


def photometry(images,pair,label):
    """Relative flux calibration on the primary and local control apertures."""
    from peaks import N, STEP, spin, bandpass, noise
    def aperture(frame,pos,r):
        px,py = np.rint(np.array(pos)*[-1,1]/STEP).astype(int)+N
        a=frame[py-13:py+14,px-13:px+14]
        if a.shape!=(27,27): return np.nan
        dy,dx=np.indices(a.shape)
        dist=np.hypot((dx-13+px-N)*STEP+pos[0],(dy-13+py-N)*STEP-pos[1])
        core=a[dist<=r*STEP]
        sky=a[(dist>=8*STEP)&(dist<13*STEP)]
        if np.isfinite(core).mean()<.9 or np.isfinite(sky).mean()<.75:return np.nan
        return np.nansum(core-np.nanmedian(sky))*len(core)/np.isfinite(core).sum()
    for r in (3,4,5):
        center=aperture(images[0],[0,0],r)
        for knot in pair[:,:2]:
            ratio=aperture(images[0],knot,r)/center
            blank=np.array([aperture(images[0],spin(knot,i*5),r) for i in range(1,72)])/center
            print('Aperture pixels, fraction, blank count and robust scale, implied H, radius m',
                r,round(ratio,6),np.isfinite(blank).sum(),
                np.round(1.4826*np.nanmedian(abs(blank-np.nanmedian(blank))),5),
                np.round(17.96-2.5*np.log10(ratio),3),np.round(771*np.sqrt(ratio),1))
    if label=="may":
        z=bandpass(images[0],.92)/noise(images[0])
        print("Other knot score",z[N-57,N+238])
        close(z[N-57,N+238],4.326,atol=.002)
    # Fit the same Gaussian and tilted sky at fixed positions in each
    # visit (no maximization over position on weak individual orbits).
    def amplitude(image,pos):
        i,j=np.rint(np.array(pos)*[-1,1]/STEP).astype(int)+N
        y,x=np.mgrid[-5:6,-5:6]
        data=image[j+y,i+x]
        dx=i+x-N+pos[0]/STEP
        dy=j+y-N-pos[1]/STEP
        use=np.isfinite(data)
        G=np.exp(-.5*(dx**2+dy**2)/1.05**2)
        D=np.stack([G,np.ones_like(G),dx,dy],axis=-1)
        return np.linalg.lstsq(D[use],data[use],rcond=None)[0][0]
    for j,knot in enumerate(pair[:,:2]):
        f=np.array([amplitude(im,knot)/amplitude(im,[0,0]) for im in images])
        if label=="may": close(f[0],[.004949,.004886][j],atol=2e-6)
        print('Matched fractions, repeat scatter, H and radius m',f,np.std(f[1:],ddof=1),
              17.96-2.5*np.log10(f[0]),771*np.sqrt(f[0]))
    # Absorbing sphere, Sun at 1 au. beta is radial acceleration / solar gravity.
    beta=3*1361/(4*299792458*1600*np.array([67.,73.,.036]))/(1.3271244e20/AU**2)
    print("Radiation beta for B, C, 36 mm dust",beta)


def propagation_check(o):
    # Independent finite displacement vs the linear impulse approximation.
    # Use a boosted accuracy on dimensionless 1-au positions. A common
    # integration for both bodies suppresses common-mode integration noise.
    import erfa
    from scipy.integrate import solve_ivp

    from dynamics import MJD0, SPEED, C, rtn

    utc = epoch("may")
    _, tai = erfa.utctai(MJD0, utc)
    reception = tai + 32.184 / 86400
    earth = erfa.epv00(MJD0, reception)[0]["p"]

    def rhs(t, y):
        return np.concatenate(
            [np.r_[a[3:], o.gravity(t, a[:3])[0]] for a in y.reshape(2, 6)]
        )

    for t0, vel in (B, EARLY, LATE):
        p = o.state(t0)[0]
        z = p.copy()
        z[3:] += rtn(p) @ vel * SPEED
        arc = solve_ivp(
            rhs,
            (t0, reception),
            np.r_[p, z],
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
            dense_output=True,
            max_step=16,
        )
        assert arc.success
        units = []
        for j in (0, 1):
            emission = reception
            for _ in range(5):
                r = arc.sol(emission).reshape(2, 6)[j, :3] - earth
                emission = reception - np.linalg.norm(r) / C
            units.append(r / np.linalg.norm(r))
        east = np.cross([0, 0, 1], units[0])
        east /= np.linalg.norm(east)
        direct = (
            ARC * np.stack([east, np.cross(units[0], east)]) @ (units[1] - units[0])
        )
        miss = direct - predict(o, o.matrix([utc])[0], (t0, vel))
        print("nonlinear minus tangent plane (mas)", miss * 1000)
        assert np.linalg.norm(miss) < 0.001


if __name__ == "__main__":
    orb = Orbit(end=CHECKS[-1] + 1)
    propagation_check(orb)
    images, pair = fields(orb)
    native_positions = pixels(orb, pair)
    dynamics(orb, images, pair, native_positions)
    import mutual
    inner=points(images,pair,"inner")
    gap=points(images,pair)
    mutual.compare(orb,inner,gap,BRANCHES,B_RANGE,CHECKS)
    for rows in (inner,gap):
        # No common-origin constraint. Allow independent 3D position and velocity.
        mat=(orb.matrix(rows[:-1,0])[:,:,:6]/rows[:-1,3:,None]).reshape(-1,6)
        proj=orb.matrix([rows[-1,0]])[0,:,:6]
        print("Unconstrained May position errors",np.sqrt(np.diag(proj@np.linalg.inv(mat.T@mat)@proj.T)))
    for label in ("2015","2018","may"):
        im=pk.load(label)
        knots=pk.search(im)[:2][::-1] if label!="may" else pair
        print(label)
        photometry(im,knots,label)
    from dynamics import MU
    for beta in (1.e-8,1.e-5):
        print("Radiation beta, 2015 to May 2024",beta,orb.matrix([gap[-1,0]])@orb.impulse(gap[0,0])[:,3]*(beta*MU*1e12))
    print(
        "PASS · both old pairs recovered, no locked late association, two retrospective peaks"
    )
