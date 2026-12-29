"""Native samples in one roll with the other as a matched reference."""

import numpy as np

from stis import blur
from webb import window


def modelset(j, n=3, pair=True, wide=False, provider=window):
    a, xy, m = provider(j)
    y, x = np.mgrid[-n : n + 1, -n : n + 1]
    # sample registered native postage stamps centered on whole-pixel shifts around prediction
    yy, xx = np.mgrid[-54:195, -160:150] if wide else np.mgrid[-48:81, -125:126]
    ij = np.rint(xy).astype(int)
    dx, dy = (xy - ij).T
    columns = []
    for b, (u, v) in zip(a, ij):
        res = b - blur(b, 4)
        columns.append(
            np.lib.stride_tricks.sliding_window_view(res, x.shape)[
                v + yy - n, u + xx - n
            ]
        )
    if j != 102 and pair:
        base = provider(j + 1 if j % 2 else j - 1)[0]
        for b, (u, v) in zip(base, ij):
            res = b - blur(b, 4)
            columns.append(
                np.lib.stride_tricks.sliding_window_view(res, x.shape)[
                    v + yy - n, u + xx - n
                ]
            )
    X = np.stack(columns, axis=2).reshape(xx.size, -1)
    good = np.isfinite(X).all(1) & (np.max(abs(X), axis=1) < 180)
    miss = ~np.isfinite(X)
    X[miss] = 0
    # restrict control area to avoid majority of spike, adjust using scatter
    rms = np.mean(X**2, axis=1) ** 0.5
    ok = good & (np.hypot(yy, xx).ravel() > 21) & (rms < np.median(rms[good]) * 1.75)

    def psf(s=0.65, h=0, v=0):
        dy0 = y - dy[:, None, None] - v
        dx0 = x - dx[:, None, None] - h
        rr = dx0**2 + dy0**2
        core = (
            (
                np.exp(-0.5 * rr / s**2) / s**2
                - np.exp(-0.5 * rr / (s**2 + 16)) / (s**2 + 16)
            )
            / 2
            / np.pi
            / 0.02222
        ).ravel()
        return np.r_[core, np.zeros(X.shape[1] - len(core))]

    if j != 102 and pair:
        shift = np.mean(provider(j + 1 if j % 2 else j - 1)[1] - xy, axis=0)
        ok &= np.hypot(xx - shift[0], yy - shift[1]).ravel() > 21
    return X, ok, miss, psf, m, xx, yy


def solve(X, ok, miss, f, reg=0.01, train=None):
    import scipy.linalg as la

    cov = np.cov((X[ok] if train is None else train).T)
    P = la.cho_solve(
        la.cho_factor(cov + np.eye(len(cov)) * np.median(cov.diagonal()) * reg),
        np.eye(len(cov)),
    )
    pf = P @ f
    den = f @ pf
    wt = pf / den
    v = X @ wt
    bad = np.where(miss.any(axis=1))[0]
    cnt = miss[bad].sum(1)
    v[bad[cnt > 24]] = np.nan
    for length in np.unique(cnt[cnt <= 24]):
        sub = bad[cnt == length]
        idx = np.where(miss[sub])[1].reshape(-1, length)
        block = P[idx[:, :, None], idx[:, None, :]]
        right = pf[idx]
        mod = np.linalg.solve(block, right[..., None])[..., 0]
        new = den - np.sum(mod * right, axis=1)
        delta = np.zeros((len(sub), len(f)))
        np.put_along_axis(delta, idx, mod, axis=1)
        adj = np.sum((delta @ P) * X[sub], axis=1)
        v[sub] = np.where(new > den * 0.60, (v[sub] * den - adj) / new, np.nan)
    return v


def sw(j, n=3, pair=True, reg=0.01):
    X, ok, miss, psf, m, xx, _yy = modelset(j, n, pair)
    s = [0.99, 0.89, 0.75, 0.65][(min(j, 8) - 1) // 2]
    f = psf(s)
    v = solve(X, ok, miss, f, reg).reshape(xx.shape)
    err = np.std(v[ok.reshape(v.shape)])
    return v, err, m, miss.sum(axis=1).reshape(xx.shape), ok.reshape(xx.shape)


def cross(j, spread=1.0, omit=None, provider=window, pair=True):
    # Exclude a 16-column guard around each blind 40-column stripe.
    X, ok, miss, psf, m, xx, _yy = modelset(j, wide=True, provider=provider, pair=pair)
    s = [0.99, 0.89, 0.75, 0.65][(min(j, 8) - 1) // 2]
    f = psf(s * spread)
    if omit is not None:
        keep = np.arange(len(f)) // 49 % 5 != omit
        X = X[:, keep]
        miss = miss[:, keep]
        f = f[keep]
    v = np.empty(xx.size)
    for k in range(4):
        d = (xx.ravel() + 20 - 40 * k) % 160
        take = d < 40
        train = ok & (d >= 56) & (d < 144)
        v[take] = solve(X[take], None, miss[take], f, train=X[train])
    v = v.reshape(xx.shape)
    # Robust reference scale from native blank sky, retained bright
    # contaminants stay in the empirical trials.
    e = np.median(abs(v[ok.reshape(xx.shape)])) / 0.67449
    return v, e, m


def field(j, v, e, m):
    from scipy.ndimage import map_coordinates

    # 30 mas tangent cells. Large enough for translated search footprints.
    y, x = np.mgrid[-175:176, -185:76]
    p = m @ np.stack([x * 30, y * 30]).reshape(2, -1)

    def project(im, order):
        return map_coordinates(
            im, [p[1] + 54, p[0] + 160], order=order, cval=np.nan
        ).reshape(x.shape)

    local = np.sqrt(blur(np.minimum((v / e) ** 2, 16), 12))
    z = project(np.nan_to_num(v / e), 3) / project(np.maximum(local, 0.7), 1)
    z[project(np.isfinite(v).astype(float), 1) < 0.99] = np.nan
    return z, project(np.nan_to_num(v), 3), project(local, 1) * e


def stability(j):
    # At the fixed pixel use the same training stripe as in cross().
    X, ok, miss, psf, _, xx, yy = modelset(j, wide=True)
    sig = [0.99, 0.89, 0.75, 0.65][(j - 1) // 2]
    x = xx.ravel()
    train = ok & (((x + 20) % 160) >= 56) & (((x + 20) % 160) < 144)
    target = ((xx == 0) & (yy == 0)).ravel()
    result = []
    for drop, spread in [(i, 1.0) for i in range(5)] + [
        (None, 0.8),
        (None, 1.3),
        (None, 1.0),
    ]:
        keep = np.arange(X.shape[1]) // 49 % 5 != (-1 if drop is None else drop)
        f = psf(sig * spread)[keep]
        result.append(
            solve(
                X[target][:, keep],
                None,
                miss[target][:, keep],
                f,
                train=X[train][:, keep],
            )[0]
        )
    return result


def jump_sensitivity(flags):
    """Change only the fixed-position fit. The high-pass maps and training stay fixed."""
    from inject import JS

    values = []
    for j, f, g in zip(JS[:8], flags, flags[np.arange(8) ^ 1], strict=True):
        X, ok, miss, psf, _, xx, yy = modelset(j, wide=True)
        x = xx.ravel()
        train = ok & (((x + 20) % 160) >= 56) & (((x + 20) % 160) < 144)
        target = ((xx == 0) & (yy == 0)).ravel()
        q = np.stack([f[:, 0], g[:, 1]]).ravel()
        assert not np.any((q & 1 != 0) & ~miss[target].ravel())
        masked = miss[target] | ((q & 5) != 0)
        sig = [0.99, 0.89, 0.75, 0.65][(j - 1) // 2]
        flux = solve(X[target], None, masked, psf(sig), train=X[train])[0]
        values.append([masked.sum(), flux])
    return np.asarray(values)


def split_profiles():
    """Retrospective tests with independent photon sets, including injected stars."""
    from inject import JS, implant, places

    ix, iy = np.rint(places().T / 30).astype(int)
    ix, iy = ix + 185, iy + 175
    out, forced, fake, increment = [], [], [], []
    for reference, take in (
        (False, slice(None)),
        (True, slice(0, None, 2)),
        (True, slice(1, None, 2)),
    ):
        z, stars, added = [], [], []
        for j in JS[:8]:

            def measure(provider):
                def subset(k):
                    a, xy, m = provider(k)
                    return a[take], xy[take], m

                return field(j, *cross(j, provider=subset, pair=reference))[:2]

            score, raw = measure(window)
            injected, flux = measure(implant)
            z.append(score)
            stars.append(injected[iy, ix])
            added.append(flux[iy, ix] - raw[iy, ix])

        def angles(a):
            b = np.clip(a, -4, 4)
            return np.stack([b[::2].sum(0), b[1::2].sum(0)]) / 2

        out.append(angles(z))
        fake.append(angles(stars))
        forced.append(np.asarray(z)[:, 175, 185])
        increment.append(added)
    return dict(
        disjoint=np.array(out, dtype="f2"),
        checks=np.array(fake, dtype="f4"),
        channel=forced,
        increment=np.array(increment, dtype="f4"),
    )
