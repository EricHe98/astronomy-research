"""Retrospective velocity and phase controls with real dwarf spectra."""

from empirical import *
from orbit import search, shuffled
from scipy.signal import correlate


def corr(x, r, w, tm):
    grid = np.arange(np.floor(x[0]), np.ceil(x[-1]) + 1)
    q = x - grid[0]
    j = np.minimum(q.astype(int), len(grid) - 2)
    p = q - j

    def scatter(a):
        return np.bincount(j, weights=(1 - p) * a, minlength=len(grid)) + np.bincount(
            j + 1, weights=p * a, minlength=len(grid)
        )

    a, f = tm
    z = np.interp(np.arange(grid[0] - 240, grid[-1] + 241), a, f, left=0, right=0)

    def cross(a, b):
        return correlate(a, b, mode="valid", method="fft")[::-1]

    return cross(z, scatter(w * r)), cross(z * z, scatter(w))


def prof(scores, tm):
    return np.array(
        [
            [corr(a, b, c, t) for a, b, c in zip(x, r, w)]
            for (x, w, r, _), t in zip(scores, tm)
        ]
    ).transpose(2, 0, 1, 3)


def run(build=False):
    saved = {} if build else np.load("comparison.npz")
    if build:
        m, b, u = data("fit+reserve")
        g, ka, scores = prepare(m, b, u)
        saved.update(m=m, u=u, g=g)
    else:
        m, u, g = saved["m"], saved["u"], float(saved["g"])
    velocities = np.arange(30.0, 161.0)
    checks = []
    for k in (7603200, 8120608):
        if build:
            saved[str(k)] = prof(scores, empirical(k)).sum(1)
        p = saved[str(k)]
        for z in (velocities, np.array([87.67])):
            null = shuffled(p, g, u, k=z, n=9999, seed=6221)
            print(
                k,
                search(p, g, u, z),
                np.std(null),
                np.sum(null[1:] >= null[0]),
                np.percentile(null, [95, 99, 99.9]),
            )
            if len(z) > 1:
                checks.append(null)
        # Shift all phases coherently to preserve velocity distribution.
        ph = np.arange(500) / 500
        uu = np.array(
            [projected(m[:, 0] + 7.44837568 * t, stars().loc[TARG]) for t in ph]
        )
        r = np.array([search(p, g, v, velocities) for v in uu])
        print(
            "phase", r[:, 1].argmax() / 500, r[:, 1].max(), (r[:, 1] >= r[0, 1]).sum()
        )
    for t, gg in [(3000, 5), (3300, 5), (3500, 5), (3700, 4.5), (5200, 4.5)]:
        if build:
            tm = []
            for x, w, r, _ in scores:
                grid = np.arange(x.min() - 440, x.max() + 440)
                tm.append((grid, template(grid, t, gg, 3)))
            saved[str(t)] = prof(scores, tm).sum(1)
        p = saved[str(t)]
        z = shuffled(p, g, u, k=velocities, n=9999, seed=6221)
        checks.append(z)
        print(t, search(p, g, u), np.sum(z[1:] >= z[0]))
    z = np.max(checks, axis=0)
    print("pooled", z[0], np.sum(z[1:] >= z[0]))
    assert np.sum(z[1:] >= z[0]) == 881
    if build:
        saved["inject"] = inject(m, b, u, g, scores)
        np.savez_compressed("comparison", **saved)
    trial(saved["7603200"], saved["inject"], u, g)


def inject(m, b, u, g, scores):
    other = empirical(8120608)
    tm = empirical(7603200)
    extra = []
    for (x, w, r, remove), (grid, values) in zip(scores, other):
        t = np.interp(x - g + 87.67 * u[:, None], grid, values, left=0, right=0)
        extra.append((x, w, remove(t), remove))
    return prof(extra, tm).sum(1)[0]


def trial(p, add, u, g):
    n = 500
    # A common random sign for all three chips in each visit.
    signs = np.random.default_rng(4751).choice([-1, 1], size=(n, len(u)))
    for f in (0, 0.015, 0.025, 0.035):
        peaks = np.array(
            [
                search(np.array([p[0] * sign[:, None] + f * add, p[1]]), g, u)
                for sign in signs
            ]
        )
        print(
            f,
            "recovered within 6",
            np.sum(abs(peaks[:, 0] - 87.67) < 6),
            "z<=observed",
            np.sum(peaks[:, 1] <= 3.6553),
            "16,50,84",
            np.round(np.percentile(peaks[:, :2], [16, 50, 84], axis=0), 2),
        )


if __name__ == "__main__":
    run(True)
