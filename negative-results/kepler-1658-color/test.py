"""Passband transfer for the two geometries and finite-cadence injection checks."""

from events import *
from obtain import catalog, keys, read, CACHE
from scipy.special import roots_legendre

# Claret & Bloemen (2011) J/A+A/529/A75/table-af Kp L A, Claret (2017)
# J/A+A/600/A30/table25 ATLAS LSM. Solar abundance, 2 km/s, Teff/log g given.
LD = {
    "F": [[0.3144, 0.3083], [0.2242, 0.3158]],  # 6250/3.5
    "K": [[0.6270, 0.1082], [0.4757, 0.1731]],
}  # 4750/4.5


def disk(b, k, width, ld, back=False):
    # Gaussian quadrature in annuli across the occulted stellar disk.
    x = np.linspace(0, width / 2, 801)
    z = np.sqrt(b * b + ((1 + k) ** 2 - b * b) * (2 * x / width) ** 2)
    if back:
        z, k = z / k, 1 / k
    a, c = ld
    t, w = roots_legendre(160)
    r = (t + 1) / 2
    angle = np.arccos(
        np.clip(
            (r**2 + z[:, None] ** 2 - k * k)
            / (2 * np.maximum(1.0e-12, z[:, None]) * r),
            -1,
            1,
        )
    )
    v = 1 - np.sqrt(1 - r * r)
    y = (angle / np.pi) @ (w * r * (1 - a * v - c * v * v)) / (1 - a / 3 - c / 6)
    return x, y


def evaluate(d, x, step):
    return np.interp(
        abs(x[:, None] + step[:, None] * np.linspace(-0.475, 0.475, 20)), *d, right=0
    ).mean(1)


def coefficient(q, shape):
    x = np.linspace(-1.6, 1.6, 1001)
    h = x * 0 + 0.001
    m = silhouette(x, h, *shape)
    m -= m.mean()
    return m @ evaluate(q, x, h) / (m @ m)


def limb(shape, star, b, k):
    return np.divide(
        *[coefficient(disk(b, k, shape[0], u), shape) for u in LD[star][::-1]]
    )


def predictions(color, shape):
    r = color[:, 1:] / color[0, 1:]
    print("limb K F", limb(shape, "K", 0.05, 0.27), limb(shape, "F", 0.947, 0.037))
    for i, j in [(5, 9), (4, 8), (7, 11)]:
        den = 0.9827 + 0.01724 * r[i] + 0.00006 * r[j]
        print(
            "B,C",
            color[i, 0],
            color[j, 0],
            r[i] * limb(shape, "K", 0.05, 0.27) / den,
            r[j] / den,
        )
    print(
        "F edge",
        [
            (b, limb(shape, "F", b, k))
            for b, k in [(0.93, 0.035), (0.947, 0.037), (0.96, 0.04), (0.975, 0.045)]
        ],
    )


def objects(stage, mission):
    return [(k[2], *read(k)) for k in keys(stage) if k[1] == mission]


def samples(obs, phase):
    return np.vstack(
        [windows(catalog()[TARGET], d, h, b, phase, True) for b, d, h in obs]
    )


def run_null(obs, shape, sec):
    # Each phase is a different placement of the whole ephemeris on the same data.
    # These are correlated samples of a noise floor, not independent p-value trials.
    out = []
    phases = np.r_[np.linspace(0.08, 0.41, 34), np.linspace(0.58, 0.92, 35)]
    for phase in phases:
        a = samples(obs, phase)
        r = Profile(a)
        stats = []
        for s, back in [(shape, False), (sec, True)]:
            z = r.estimate(s)
            stats.extend(combine(z)[:2])
            # Inject limb-darkened physical overlaps, not the fitted trapezoid.
            q = disk(0.05, 0.27, 0.90, [0, 0] if back else LD["K"][1], back)
            norm = coefficient(q, s)
            model = evaluate(q, a[:, 0], a[:, 5]) / norm
            for scale in ([64, 146] if back else [1315, 1600]):
                f = a.copy()
                f[:, 1] -= scale * model
                stats.extend(combine(Profile(f).estimate(s))[:2])
        out.append(stats)
    return np.array(out)


def summary(out):
    for j in (0, 6):
        f = np.std(out[:, j], ddof=1)
        print("null", out[:, j].mean(), f, np.percentile(out[:, j], [2.5, 97.5]))
        for i in [j + 2, j + 4]:
            w = out[:, i]
            print(
                "inject",
                w.mean(),
                np.std(w, ddof=1),
                "detect",
                np.sum(w > 3 * np.maximum(f, out[:, i + 1])),
                len(w),
            )


if __name__ == "__main__":
    k = objects("early", "K")
    sh, *shape = Profile(samples(k, 0)).shape()
    preds = predictions(np.load(CACHE / "color.npy"), shape)
    sec = [shape[0], shape[1], 0.0]
    t = objects("early", "T")
    for obs in [k, t]:
        a = run_null(obs, shape, sec)
        summary(a)
