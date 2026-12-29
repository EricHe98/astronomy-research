"""Measure published, spline-flattened R-band eclipse composites (Baptista & Catalán, Fig. 1)."""

import numpy as np


def read():
    from obtain import CACHE
    import hashlib, requests, tarfile

    path = CACHE / "baptista.src"
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        req = requests.get("https://arxiv.org/src/astro-ph/0012488", timeout=75)
        req.raise_for_status()
        path.write_bytes(req.content)
    with tarfile.open(path) as tf:
        data = tf.extractfile("xfig01.ps").read()
    a = data.decode("latin1")
    tokens = a[a.index("%%Page:") :].split()

    def decode(t):
        return [(ord(t[j]) & 63) * 64 + (ord(t[j + 1]) & 63) for j in [0, 2]]

    lines = []
    for i, t in enumerate(tokens):
        if t == "M":
            lines.append([decode(tokens[i + 1])])
        if t == "D":
            lines[-1].append(decode(tokens[i + 1]))
    out = []
    for i, p in enumerate(lines):
        if len(p) <= 65:
            continue
        # A square per *observed* bin. The following three-point tick is
        # centered at conjunction. The smooth model is not used as data.
        points = lines[i - len(p) - 1 : i - 1]
        assert all(len(l) == 5 and l[0] == l[-1] for l in points)
        x, y = np.mean(np.asarray(points)[:, :4, :], axis=1).T
        assert np.max(abs(x - np.array(p)[:, 0])) <= 0.5
        tick = lines[i - 1]
        assert len(tick) == 3
        x0 = (tick[0][0] + tick[1][0]) / 2
        # Axes: one cycle per 800.5 units and 25 mJy over 1437 units.
        phase = np.round((x - x0) / 800.5 / 0.003) * 0.003
        out.append(np.array([phase, (y - 573) / 1437 * 25]))
    assert [a.shape[1] for a in out] == [104, 103, 95, 87, 71, 99, 104, 117]
    return np.hstack(out), hashlib.sha256(data).hexdigest()


def rband(data, outer=0.12, core=0.020):
    curves = np.split(data, np.cumsum([104, 103, 95, 87, 71, 99, 104]), axis=1)
    rows = []
    for u, v in curves:
        # d and e lack the early shoulder, so use the flat outer segment on
        # either available side of each already rectified curve.
        f = np.median(v[abs(u) >= outer])
        med = lambda ok: np.median(v[ok]) if sum(ok) >= 5 else np.nan
        rows.append(
            [
                f,
                med(abs(u) <= core),
                med((u >= -0.1) & (u <= -0.045)),
                med((u >= 0.045) & (u <= 0.1)),
            ]
        )
    a = np.array(rows)
    down = a[[5, 4, 3]]
    assert np.all(np.diff(down[:, 0]) > 0)
    assert down[0, 0] < a[0, 0] < a[1, 0] < down[-1, 0]
    matched = np.array([np.interp(a[:2, 0], down[:, 0], c) for c in down.T]).T
    return a, matched, (matched - a[:2]) / (a[2, 0] - a[7, 0])
