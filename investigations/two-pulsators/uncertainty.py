"""Error transport for two clocks and a photocenter. No mass or brightness priors."""

from types import SimpleNamespace

import numpy as np

from motion import AU, YEAR, ellipse, fit, masses, model, plate, solve


def recover(x, r, y, sig):
    """Batch free sky fits by projecting off the five nuisance columns."""
    a = plate(x)
    b = a / sig[:, None]
    pinv = np.linalg.pinv(b)
    q = np.linalg.qr(b, mode="reduced")[0]
    u, v = ellipse(x[None, :, 0], r)
    h = (np.stack([u, v], axis=2)[:, :, :, None] * b[None, :, None, :2]).reshape(
        -1, len(x), 4
    )
    h0 = h - q @ (q.T @ h)
    w = y[:, :, None] / sig[None, :, None]
    ht = h0.transpose(0, 2, 1)
    z = np.linalg.solve(ht @ h0, ht @ (w - q @ (q.T @ w)))
    plx = (pinv[4] @ (w - h @ z)).ravel()
    sky = z.reshape(-1, 2, 2)
    axis = np.linalg.norm(sky, ord=2, axis=(1, 2))
    ci = np.clip(np.linalg.det(sky) / axis**2, -1.0, 1.0)
    return ci, axis, plx


def draw(r, x, n=2048, style="blocks", seed=281):
    rng = np.random.default_rng([seed, int(r.KIC)])
    samples = {}
    names = ["P", "e", "tp", "w", "a1", "a2"]
    normals = rng.standard_normal((len(names), n, 1))
    if style == "coupled":
        # Stress correlated timing errors, not a posterior reconstruction.
        normals[2] = normals[0]
        normals[3] = -normals[0]
        normals[5] = normals[4]
    for name, a in zip(names, normals):
        error = np.where(a > 0, getattr(r, "E_" + name), getattr(r, "e_" + name))
        samples[name] = getattr(r, name) + a * error
    samples["e"] = np.clip(samples["e"], 0.0, 0.98)
    # Resample whole time blocks of residuals about the free orbit.
    f = fit(x, r)
    err = np.hypot(x[:, 4], 0.15)
    if style == "floor":
        noise = rng.normal(size=(n, len(x))) * err
    else:
        lab, ix = np.unique(
            np.floor((x[:, 0] - x[0, 0]) / 91.3125), return_inverse=True
        )
        noise = (
            rng.choice([-1, 1], size=(n, len(lab)))[:, ix]
            * (x[:, 3] - f.pred)
            * np.sqrt(len(x) / (len(x) - 9))
        )
    c, a, p = recover(x, SimpleNamespace(**samples), f.pred + noise, err)
    s = SimpleNamespace(**{k: x.ravel() for k, x in samples.items()})
    light = a / p * AU * np.sqrt(1 - c * c) / (s.a1 + s.a2)
    frac = s.a1 / (s.a1 + s.a2)
    return np.c_[
        np.degrees(np.arccos(abs(c))), *masses(s, c), frac - light, frac + light, a, p
    ]


def checks(x, r):
    """Diagnostic sensitivity. Semester deletion and scanning-harmonic terms."""
    sem = np.floor((x[:, 0] - x[0, 0]) / (YEAR / 2))
    studies = []
    for k in np.unique(sem):
        studies.append(fit(x, r, train=sem != k).inc)
    for floor in (0.08, 0.3):
        studies.append(fit(x, r, floor=floor).inc)
    if np.any(x[:, 6]) and np.sum(x[:, 6] == 0) > 20:
        studies.append(fit(x, r, train=x[:, 6] == 0).inc)
    phi = np.radians(x[:, 1])
    for nuisance in [
        np.c_[np.sin(2 * phi), np.cos(2 * phi)],
        np.c_[np.sin(3 * phi), np.cos(3 * phi)],
        model(x, r, "acc")[:, 5:],
    ]:
        m = np.c_[model(x, r), nuisance]
        b = solve(m, x[:, 3], np.hypot(x[:, 4], 0.15))[0]
        sig = np.linalg.svd(b[5:9].reshape(2, 2), compute_uv=False)
        studies.append(np.degrees(np.arccos(sig[1] / sig[0])))
    return np.array(studies)


def masses_at(r, i):
    return masses(r, np.cos(np.radians(i)))
