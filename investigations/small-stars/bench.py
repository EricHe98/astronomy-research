"""Velocity controls. Published masses enter only after fitting."""

import numpy as np
from obtain import stars
from orbit import twolines, amps, projected, search, shuffled

REF = {
    5285607: (1.557, 1.346),
    6864859: (1.411, 1.354),
    6778289: (1.512, 1.092),
    4285087: (1.135, 1.101),
    6131659: (0.942, 0.703),
    6781535: (1.003, 1.034),
}


def build():
    from extract import correlation, pixels
    from lines import inject

    result = {}
    for k in REF:
        m, b = pixels(k, "cal")
        result[str(k)] = np.c_[m, correlation(b).sum(1)]
    for j in range(1, 10):
        m, b = pixels(-j, "field")
        t, u, p = inject(m, b, j)
        result[f"t{j}"], result[f"u{j}"], result[f"p{j}"] = t, u, p
    np.savez_compressed("standards", **result)


def run(results, frac=0.4, low=20):
    s = stars()
    for k, mass in REF.items():
        a = results[str(k)]
        u = projected(a[:, 0], s.loc[k])
        fits = np.array([twolines(a[:, 5:], u, f) for f in (1, 0, frac)])
        ref = amps(*mass, s.loc[k])
        assert np.all(abs(fits[-1, 1:3] - ref) <= np.maximum(5, 0.08 * ref))
        print(
            k,
            ref.round(1),
            fits[:, :3].round(1).ravel(),
            np.all(abs(fits[-1, 1:3] - ref) <= np.maximum(5, 0.08 * ref)),
        )
    kt = np.arange(float(low), 181.0)
    for j in range(1, 10):
        t, u, p = [results[f"{key}{j}"] for key in "tup"]
        rec = []
        for amp in (0, 0.015, 0.03, 0.05):
            z = np.array([p[0] + amp * p[2], p[1]])
            r = search(z, t[3], u, kt)
            null = shuffled(z, t[3], u, k=kt, n=1999, seed=450 + j)
            rec.append([r[0], r[1], sum(null[1:] >= null[0] - 1e-8)])
        assert rec[0][2] >= 20 and all(
            abs(v[0] - t[2]) <= 2 and v[2] < 20 for v in rec[1:]
        )
        print(j, t[2], np.array(rec).round(1).ravel(), flush=True)


def build_field(blend=False):
    from extract import pixels
    from lines import inject

    d = {}
    for j in range(1, 9):
        m, b = pixels(-100 - j, "control")
        train = m[:, 2] != 7441
        assert train.sum() == 17 and (~train).sum() == 8
        t, u, p = inject(m, b, j, train, blend=blend)
        d[f"t{j}"], d[f"u{j}"], d[f"p{j}"] = t, u, p.astype("f4")
    np.savez_compressed("diluted" if blend else "fields", **d)


def field(d):
    counts = np.zeros(3, int)
    for j in range(1, 9):
        t, u, p = [d[f"{key}{j}"].astype(float) for key in "tup"]
        res = []
        for f in (0, 0.015, 0.03):
            z = np.array([p[0] + f * p[2], p[1]])

            full = z.sum(1)
            a = full[:, :17]
            b = full[:, 17:]
            tr = search(a, t[3], u[:17])
            kt = tr[:1]
            det = [
                search(q[:, :17], t[3], u[:17], kt)[1] for q in z.transpose(1, 0, 2, 3)
            ]
            null = shuffled(a, t[3], u[:17], n=1999, seed=450 + j)
            reserve = shuffled(b, t[3], u[17:], k=kt, exact=True)
            reverse = search(b, t[3], u[17:], -kt)
            res.append(
                [
                    tr[0],
                    tr[1],
                    sum(null[1:] >= null[0] - 1e-8),
                    sum(v > 0 for v in det),
                    reserve[0],
                    reverse[1],
                    sum(reserve >= reserve[0] - 1e-8),
                ]
            )
        ks, score, n, positive, s, r, rank = np.array(res).T
        ok = (
            (n < 20)
            & (positive >= 2)
            & (rank <= 403)
            & (s > np.maximum(0, r))
            & (score > 0)
        )
        ok[1:] &= abs(ks[1:] - t[2]) <= 5
        counts += ok
        print(
            j, "true", t[2], "found", ks, "exceed", n, "reserve rank", rank, "pass", ok
        )
    print("pass counts", counts)
    return list(counts)


if __name__ == "__main__":
    build()
    run(np.load("standards.npz"))
    build_field()
    field(np.load("fields.npz"))
    build_field(True)
    field(np.load("diluted.npz"))
