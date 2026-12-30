import numpy as np
from tracks import fit, signal, peak, profile, shuffle, interp, VEL, reassign
from scipy.optimize import minimize
from calibrate import unpack
from spectra import V, phase
from science import VARIANTS


def evaluate(inst):
    with np.load(inst.lower() + ".npz") as d:
        m, p = unpack(d, "base")
        u = signal(m[:, 0])
        h = d["primary"]
        print(inst, d["length"], flush=True)
        va = np.array(
            [[peak(V, row) if np.max(row) > 0 else np.nan for row in a] for a in h]
        )
        print(
            np.c_[m[:, 0] - 2450000, phase(m[:, 0]), m[:, 1], m[:, 3:5], va.T].round(3)
        )
        for name in VARIANTS:
            _, q = unpack(d, name)
            print(name, fit(q, u).round(5), flush=True)
        opt = fit(p, u)
        for a in p:
            print("arm", fit([a], u).round(5))
        year = m[:, 0] > (2457000 if inst == "APOGEE" else 2460676)
        for mask in [~year, year]:
            print("era", mask.sum(), fit(p, u, mask).round(5))
        for k in [20, 27.0, -opt[0], opt[0]]:
            print("fixed", k, fit(p, u, speed=np.array([k])))
        jack, emp, marks, rv = free_epochs(m, p)
        print("velocity", np.c_[rv, opt[0] * u + opt[1]].round(2))
        print("phase+aliases", sense(p, m))
        print(
            "jack",
            jack.min(axis=0),
            jack.max(axis=0),
            jack.std(axis=0) * np.sqrt(len(m) - 1),
        )
        return opt


def sense(p, m):
    b = m[:, 0]
    u = signal(b)
    opt = fit(p, u)
    k, g = opt[:2]

    def obj(z):
        return -profile(p, z[1] + z[0] * signal(b, z[2]))[0]

    ph = minimize(
        obj,
        [k, g, 0],
        method="Nelder-Mead",
        bounds=[(0, 70), (-60, 60), (-0.25, 0.25)],
        options={"xatol": 1e-6},
    )
    assert ph.success
    # Change the frequency around the center of the spectroscopy to avoid
    # arbitrarily losing a candidate alias to a decades-long phase extrapolation.
    aliases = []
    for f in [-1.0, -1 / 365.25, -1 / np.ptp(b), 1 / np.ptp(b), 1 / 365.25, 1.0]:
        ua = -np.sin(2 * np.pi * (phase(b) + f * (b - np.mean(b))))
        aliases.append([f, *fit(p, ua)])
    return [*ph.x, -ph.fun], np.array(aliases)


def trace(p, b, training):
    # Two displays. A velocity map with the common spectrum removed and
    # no knowledge of orbit. A conditional velocity using only the OTHER
    # nights to restore the moving lines in the reference spectrum.
    watch = []
    for h in range(len(b)):
        use = np.arange(len(b)) != h
        k, g = training[h, :2]
        i, r = interp(g + k * signal(b[use]))
        d = np.zeros((3, len(VEL)))
        for n, a, w in p:
            if w[h] == 0 or w[use].sum() == 0:
                continue
            ew = w[use] / w[use].sum()
            z = n[h] - ew @ n[use]
            f = profile([(n, a, w)], g + k * signal(b[use]), use)[1]
            t = ew @ ((1 - r[:, None]) * a[i] + r[:, None] * a[i + 1])
            d += w[h] * np.array([z, z + f * t, a.diagonal()])
        watch.append(d[:2] / np.sqrt(d[2]))
    marks = np.array(watch)
    mask = (VEL >= -90) & (VEL <= 45)
    # No window centered on the fitted orbit. Retain off-track maxima.
    rv = np.array([peak(VEL[mask], row[mask]) for row in marks[:, 1]])
    return marks, rv


def free_epochs(m, p):
    u = signal(m[:, 0])
    jk = np.array([fit(p, u, np.arange(len(m)) != i) for i in range(len(m))])
    empirical = jk.std(axis=0) * np.sqrt(len(m) - 1)
    image, rv = trace(p, m[:, 0], jk)
    return jk, empirical, image, rv


def spot(d):
    values = []
    for j in range(3):
        gram = d[f"gram{j}"]
        r = float(d[f"ratio{j}"])
        out = []
        for vec in [np.array([1.0, 0.0]), np.array([0.0, 1.0]), np.array([r, -1.0])]:
            n = vec @ gram[1:, 0]
            v = vec @ gram[1:, 1:] @ vec
            out.extend([n / np.sqrt(v), n / v])
        pair = np.linalg.solve(gram[1:, 1:], gram[1:, 0])
        values.append([r, *out, *pair])
    return np.array(values)


def validate(m, p, k, count=9999):
    b = m[:, 0]
    u = signal(b)
    groups = (b > 2457000) if len(m) == 11 else (b > 2460676)
    res = []
    for key in [None, groups]:
        sims = shuffle(p, u, k, n=count, blocks=key)
        res.append(
            [
                sims[0],
                sum(sims[1:] >= sims[0]),
                np.quantile(sims[1:], 0.99),
                max(sims[1:]),
            ]
        )
    return np.array(res)


def compare(m, p, k, infrared=None):
    # Fixed K, nuisance offsets fit separately by era. A shared light ratio.
    u = signal(m[:, 0])
    b = m[:, 0]
    if infrared is None:
        infrared = len(m) == 11
    era = b > (2457000 if infrared else 2460676)
    a = fit(p, u, speed=np.array([k]))

    def at(g):
        return profile(p, k * u + np.where(era, g[1], g[0]))

    r = minimize(
        lambda z: -at(z)[0], [a[1], a[1]], method="Nelder-Mead", bounds=[(-60, 60)] * 2
    )
    assert r.success
    return np.r_[r.x, at(r.x)]


def leverage(m, p, k):
    # Keep K fixed and reprofile gamma on the same discrete grid.
    u = signal(m[:, 0])
    vals = []
    for j in range(len(m)):
        idx = np.arange(len(m)) != j
        t = [tuple([a[idx], g, w[idx]]) for a, g, w in p]
        trial = shuffle(t, u[idx], k, seed=5801 + j, n=999)
        vals.append([trial[0], sum(trial[1:] >= trial[0]), trial[1:].max()])
    return np.array(vals)


def exact(p, u, k, groups):
    from itertools import permutations

    a, b = [np.flatnonzero(groups == i) for i in [False, True]]
    aa = np.array(list(permutations(a)))
    bb = np.array(list(permutations(b)))
    orders = np.column_stack(
        (np.repeat(aa, len(bb), axis=0), np.tile(bb, (len(aa), 1)))
    )
    assert np.array_equal(orders[0], np.arange(len(u)))
    z = np.concatenate(
        [reassign(p, u, k, o) for o in np.array_split(orders, 1 + len(orders) // 2000)]
    )
    return len(z), sum(z >= z[0] - 1e-8), np.max(z[1:])


def season_tests(m, p, k):
    u = signal(m[:, 0])
    yy = m[:, 0] > (2457000 if len(m) == 11 else 2460676)
    out = []
    for mask in [~yy, yy]:
        s = [(n[mask], g, w[mask]) for n, g, w in p]
        if len(m) == 11:
            from itertools import permutations

            orders = np.array(list(permutations(range(mask.sum()))))
            z = reassign(s, u[mask], k, orders)
        else:
            z = shuffle(s, u[mask], k, n=9999)
        out.append(
            [
                *fit(s, u[mask]),
                *fit(s, u[mask], speed=np.array([k]))[1:],
                int(sum(z >= z[0] - 1e-8)),
                len(z),
            ]
        )
    return np.array(out)


def rotation_rival(m, p):
    # Same narrow template on a 5.7 d spot clock, with a free phase.
    # Coarse grid followed by continuous refinement.
    from tracks import GAMMA

    speed = np.arange(4.0, 37.0, 4.0)
    b = m[:, 0] - np.min(m[:, 0])

    def u(ph):
        return -np.sin(2 * np.pi * (ph + b / 5.7))

    trials = []
    for ph in np.arange(0, 0.5, 1 / 20):
        v = fit(
            p, u(ph), speed=np.r_[-speed[::-1], speed], gamma=GAMMA[::2], refine=False
        )
        trials.append([v[2], *v[:2], ph])

    def loss(z):
        return -profile(p, z[0] * u(z[2]) + z[1])[0]

    a = minimize(
        loss,
        max(trials)[1:],
        method="Nelder-Mead",
        bounds=[(-36, 36), (-60, 60), (None, None)],
    )
    assert a.success
    return np.r_[a.x, -a.fun]


def terrestrial(m, p):
    # A residual at a fixed topocentric wavelength moves with the barycentric correction.
    from tracks import GAMMA

    return profile(p, m[:, 1] + GAMMA[:, None])[0].max()


def offset_test(m, p, k, vel):
    # Difference of epochs with a single stationary spectrum and scale across
    # epochs. Use the same A estimator in each deletion.
    def estimate(keep):
        data = m[keep]
        q = [(n[keep], g, w[keep]) for n, g, w in p]
        label = data[:, 0] > (2457000 if m.shape[0] == 11 else 2460676)
        b = compare(data, q, k, infrared=m.shape[0] == 11)
        a = np.array(
            [
                np.average(
                    np.nanmedian(vel[:, keep][:, which], axis=0),
                    weights=data[which, 4] ** 2,
                )
                for which in (~label, label)
            ]
        )
        return np.r_[b[:2], a, np.diff(b[:2] - a)]

    full = estimate(np.ones(len(m), bool))
    jack = np.array([estimate(np.arange(len(m)) != j) for j in range(len(m))])
    return (
        full,
        jack.std(axis=0) * np.sqrt(len(m) - 1),
        jack.min(axis=0),
        jack.max(axis=0),
    )
