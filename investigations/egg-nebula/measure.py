from tracks import *
import json


def match_stars(k1, k2):
    from register import C, FAMILIES

    def blend(key):
        d = pd.concat(
            [
                pd.read_csv(C / (s + "-stars.csv"), dtype={"source_id": str})
                for s in FAMILIES[key]
            ]
        )
        return (
            d[d.held & d.keep]
            .groupby("source_id")[["dx", "dy", "t", "x", "y", "pmra", "pmdec"]]
            .median()
        )

    a, b = blend(k1), blend(k2)
    tab = a.index.intersection(b.index)
    a, b = a.loc[tab], b.loc[tab]
    bias = (b - a)[["dx", "dy"]].to_numpy()
    motion = (
        a[["pmra", "pmdec"]].to_numpy() * ((b.t - a.t) / 365.25).to_numpy()[:, None]
    )
    return pd.DataFrame(
        np.c_[a[["x", "y"]], motion, motion + bias],
        index=tab,
        columns=["x", "y", "u", "v", "east", "north"],
    )


def align_test(stars):
    x = stars[["x", "y"]].to_numpy()
    pred = stars[["u", "v"]].to_numpy()
    obs = stars[["east", "north"]].to_numpy()
    delta = obs - pred
    mat = np.linalg.lstsq(np.c_[np.ones(len(x)), x], delta, rcond=None)[0]
    norm = lambda arr: np.linalg.norm(arr, axis=1)
    strain = np.linalg.svd(mat[1:], compute_uv=False)[0] * 15
    return np.r_[
        len(x),
        np.median(norm(obs)),
        np.median(norm(delta)),
        np.max(norm(delta)),
        strain,
    ]


def lobes(k1, k2):
    from scipy.signal import correlate

    def tex(k):
        im, ctr = prep(k)
        z = np.log(0.1 + np.maximum(0, np.nan_to_num(im)))
        return gaussian_filter(z, 1.4) - gaussian_filter(z, 5)

    a, b = map(tex, (k1, k2))

    def nloc(x, y, r):
        i, j = round(630 + y / 0.04), round(630 + x / 0.04)
        l = int(r / 0.04)
        x = a[i - l : i + l + 1, j - l : j + l + 1]
        y = b[i - l - 12 : i + l + 13, j - l - 12 : j + l + 13]
        ones = np.ones(x.shape)
        c = lambda aa, bb: correlate(aa, bb, mode="valid", method="fft")
        z = c(y, x - x.mean()) / (
            x.std()
            * np.sqrt(x.size)
            * np.sqrt(c(y * y, ones) - c(y, ones) ** 2 / x.size)
        )
        i, j = np.unravel_index(np.argmax(z), z.shape)

        def peak(s, j):
            if j < 1 or j >= len(s) - 1:
                return j
            return j + 0.5 * (s[j - 1] - s[j + 1]) / (s[j - 1] - 2 * s[j] + s[j + 1])

        return np.r_[(peak(z[i], j) - 12) * 40, (peak(z[:, j], i) - 12) * 40, z[i, j]]

    c = np.array([[-1, 1, 1.9], [-3, -8.3, 1.75]])
    return np.c_[c, [nloc(*row) for row in c]]


def tip_speed(l, dt):
    d = l[0] - l[1]
    return (d[:2] @ d[3:5]) / (d[:2] @ d[:2]) / dt


def bands(p):
    m = p[p.valid & (p.low >= 8)].groupby(["low", "zone"]).size().unstack().fillna(0)
    return m.index[(m.beam >= 2) & (m.waist >= 2)].to_numpy()


def metric(p, b):
    m = p[p.valid & p.low.isin(b)]
    s = (
        m.groupby(["low", "zone"])
        .speed.median()
        .unstack()
        .reindex(index=b, columns=["beam", "middle", "waist"])
    )
    return np.array(
        [
            s.beam.values.mean(),
            s.waist.values.mean(),
            (s.waist - s.beam).values.mean(),
            m.groupby("low").speed.median().reindex(b).values.mean(),
        ]
    )


def jack(p, b):
    def err(a):
        return np.sqrt(len(a) - 1) * np.std(a, axis=0)

    out = []
    for offset in [0, 10, 20]:
        group = (p.pa + offset) % 180 // 30
        out.append(err([metric(p[group != j], b) for j in range(6)]))
    out.append(err([metric(p, b[b != i]) for i in b]))
    return np.array(out)


def state(keys):
    s = match_stars(*keys)
    l = lobes(*keys)
    dt = epoch(keys[1]) - epoch(keys[0])
    a, b = [profile(*prep(k)) for k in keys]
    t = cells(a, b, dt)
    p = opposed(t)
    chi = bands(p)
    print(
        "stars (n, static error, propagated median, max, strain)",
        align_test(s),
        "lobes",
        l,
        "rate",
        tip_speed(l, dt),
    )
    print(
        "matched bands",
        chi,
        "summary",
        metric(p, chi),
        "inferred motion",
        trans(p) + PM,
        "deletions",
        jack(p, chi),
    )
    return s, l, t, p


if __name__ == "__main__":
    import sys

    state(sys.argv[1:3])
