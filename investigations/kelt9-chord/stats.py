import numpy as np

from edges import run


def stats(x):
    out = {}
    for a, s in dict.fromkeys(k[:2] for k in x):
        rows = np.array([v for k, v in x.items() if k[:2] == (a, s)])
        mu = rows.mean(0)
        # Keep two complete halves per sector as a conservative proxy for downlink blocks.
        parts = np.array_split(rows, 2)
        err = np.maximum(
            rows.std(0, ddof=1) / np.sqrt(len(rows)),
            0.5 * np.abs(parts[0].mean(0) - parts[1].mean(0)),
        )
        out[a, s] = (len(rows), mu, err)
    return out


def season(values, a, sec):
    rows = [values[a, k] for k in sec]
    avg = np.array([v[1] for v in rows])
    std = np.array([v[2] for v in rows])
    e = np.sqrt(np.sum(std**2, axis=0)) / len(rows)
    if len(rows) > 1:
        e = np.maximum(e, avg.std(0, ddof=1) / np.sqrt(len(rows)))
    return avg.mean(0), e


def compare(values, a, late=None):
    sets = {
        "T": ([57, 58], [77, 84, 85]),
        "H": ([14, 15], [74, 75, 81, 82]),
        "K": ([14, 15], [75, 82]),
    }
    early, l = sets[a]
    u, e = season(values, a, early)
    v, h = season(values, a, late or l)
    return v - u, np.hypot(e, h)


if __name__ == "__main__":
    import sys

    import edges

    data = edges.load(sys.argv[1])
    st = stats(run(data))
    for k, (n, m, e) in st.items():
        print(
            k,
            n,
            "mean",
            np.round(m[[1, 2, 3, 4, 7, 8, 11]], 3),
            "err",
            np.round(e[[1, 11]], 3),
        )
    for a in sorted({k[0] for k in data} - {"F"}):
        d, u = compare(st, a, [41, 55] if a == "K" and ("K", 82) not in data else None)
        print(a, d[[1, 2, 3, 7, 11]].round(3), u[[1, 2, 3, 7, 11]].round(3))
