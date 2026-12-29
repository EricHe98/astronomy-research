"""Visit-level significance, cross-validation and calibration for dust fades."""

import numpy as np
from crossings import combine, system, visits


def groupfit(x, signal, mode="ordinary", use=None):
    # One nuisance model for both the instrumental and sky hypotheses.
    # Chronological check uses the training plate and the same nuisance
    # parameters for both forecasts (each model gets its own plate).
    if use is None:
        use = np.ones(len(x), bool)
    base, sky, y = system(x, acc=False, chrom=True)
    dx = base[:, -1]
    th = np.radians(x[:, 1])
    t = (x[:, 0] - 57936.875) / 1000
    if mode == "raw":
        y = x[:, 3]
        base = base[:, :5]
    if mode == "nominal":
        base = base[:, :5]
    # Free zero point per field, un-gated vs gated, scan harmonic.
    gate = (x[:, 16] == 0).astype(float)
    if mode != "plain":
        base = np.c_[base, x[:, 17], gate, np.sin(2 * th), np.cos(2 * th)]
    if mode == "extended":
        base = np.c_[
            base, sky * t[:, None] ** 2, dx * t, dx * x[:, 17], np.sin(3 * th), np.cos(3 * th)
        ]
    s = x[:, 4]
    H = base / s[:, None]
    raw = np.c_[y, sky * signal[:, None]] / s[:, None]
    V = raw - H @ (np.linalg.pinv(H[use]) @ raw[use])
    r, Z = V[use, 0], V[use, 1:]
    b = np.linalg.lstsq(Z, r, rcond=None)[0]
    e = r - Z @ b
    test = V[~use]
    future = test[:, 1:] @ b
    improve = np.sum(2 * test[:, 0] * future - future**2)
    # A projected axis consisting of numerical roundoff has no measurable
    # condition number. Report it as singular on every LAPACK implementation.
    sv = np.linalg.svd(Z, compute_uv=False)
    condition = np.inf if len(sv) < 2 or sv[1] <= 1.0e-12 * sv[0] else sv[0] / sv[1]
    return b, r @ r - e @ e, e @ e, condition, r, Z, improve


def sign_test(t, r, Z, n=8192):
    # Flip all null residuals in each visit together. The two extra
    # columns are orthogonal to the nuisance fit by construction.
    q = np.linalg.qr(Z)[0]
    gl = visits(t)
    terms = np.zeros((gl.max() + 1, 2))
    np.add.at(terms, gl, r[:, None] * q)
    rng = np.random.default_rng(46123)
    draws = rng.choice([-1.0, 1.0], size=(n, len(terms))) @ terms
    return int(np.sum(np.sum(draws**2, axis=1) >= np.sum((r @ q) ** 2) - 1.0e-8))


def masks(x):
    dm = x[:, 11] - np.percentile(x[:, 11], 10)
    deep = dm >= 3
    ref = dm <= 1
    gl = visits(x[:, 0])
    days = np.unique(gl[deep])
    reserved = days[(2 * len(days)) // 3 :]
    hold = np.isin(gl, reserved)
    return dm, ref, deep, days, hold


def solve(x, kind="step", mode="ordinary"):
    dm, ref, deep, days, hold = masks(x)
    signal = deep.astype(float) if kind == "step" else np.expm1(0.4 * np.log(10) * dm)
    if deep.sum() < 2:
        return {}
    # The step uses only the two ends, excluding partial fades.
    use = ref | deep if kind == "step" else np.ones(len(x), bool)
    t = x[use]
    h = hold[use]
    w = signal[use]
    b, g, c, k, r, Z, _ = groupfit(t, w, mode)
    if not np.isfinite(k) or k >= 30:
        return dict(condition=k)
    n = sign_test(t[:, 0], r, Z)
    # Predict the dim readings only, withholding entire days including any
    # intermediate visits. No refitting on held data.
    train = ~h
    ev = train | deep[use]
    a, _, _, kc, _, _, test = groupfit(t[ev], w[ev], mode, train[ev])
    if kc >= 10 or not np.isfinite(kc) or not h.any():
        test = np.nan
    cov = np.linalg.pinv(Z.T @ Z)
    evmax = np.sqrt(max(0.0, np.linalg.eigvalsh(cov)[-1]))
    sem = np.floor((t[:, 0] - 57936.875) / 182.625)
    pars = []
    for j in np.unique(sem):
        bj, _, _, kj, _, _, _ = groupfit(t, w, mode, sem != j)
        if kj < 30:
            pars.append(bj)
    err = np.nan
    if len(pars) > 2:
        err = np.sqrt(np.linalg.eigvalsh(np.cov(np.array(pars).T, bias=True))[-1] * (len(pars) - 1))
    return dict(
        north=b[0],
        east=b[1],
        axis=np.linalg.norm(b),
        pa=np.degrees(np.arctan2(b[1], b[0])) % 360,
        gain=g,
        frac=g / (g + c),
        resid=c,
        condition=k,
        flips=n,
        train_condition=kc,
        test_gain=test,
        train_dot=a @ b,
        formal=evmax,
        semester=err,
        n_valid=len(pars),
        n_sem=len(np.unique(sem)),
    )


def score(z, accepted=False):
    x = combine(z, accepted=accepted, floor=0.50)
    row = dict(records=len(z), used=len(x))
    if len(x) < 12:
        return row
    dm, ref, deep, days, h = masks(x)
    row.update(
        max_fade=dm.max(),
        bright=ref.sum(),
        deep=deep.sum(),
        days=len(days),
        held=(deep & h).sum(),
        color=(np.isfinite(x[:, 12]) & deep).sum(),
        flagged=((x[:, 18:20].sum(1) > 0) & deep).sum(),
    )
    if deep.sum() >= 2 and ref.sum() >= 8 and len(days) >= 2:
        row.update(solve(x))
        row.update({"blend_" + k: v for k, v in solve(x, "blend").items()})
    return row


def injection(x, threshold=3.0, reps=512, seed=3856):
    # Keep the real changes in gate and flux. Use sign-randomized empirical
    # residuals by day plus full adopted measurement noise. Include colour
    # errors that change with time rather than a single fitted scale.
    dm = x[:, 11] - np.percentile(x[:, 11], 10)
    deep = dm >= threshold
    bright = dm <= 1.0
    use = deep | bright
    t = x[use]
    w = deep[use].astype(float)
    if deep.sum() < 6 or bright.sum() < 12 or len(np.unique(visits(x[:, 0])[deep])) < 3:
        return None
    b, g, c, k, r, Z, _ = groupfit(t, w)
    if k >= 10:
        return None
    residual = r - Z @ b
    base, sky, y = system(t, acc=False, chrom=True)
    phase = np.deg2rad(t[:, 1])
    H = np.c_[base, t[:, 17], t[:, 16] == 0, np.sin(2 * phase), np.cos(2 * phase)] / t[:, 4, None]
    lab = visits(t[:, 0])
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1, 1], (reps, lab.max() + 1))[:, lab]
    dw = rng.normal(size=(reps, lab.max() + 1))[:, lab] * 0.5
    noise = rng.normal(size=signs.shape) + signs * residual + dw * base[:, -1] / t[:, 4]
    noise -= noise @ np.linalg.pinv(H).T @ H.T
    phi = np.arange(reps) * 2 * np.pi / reps
    directions = np.c_[np.cos(phi), np.sin(phi)]
    coef = noise @ np.linalg.pinv(Z).T
    sigma = np.sqrt(np.linalg.eigvalsh(np.linalg.inv(Z.T @ Z))[-1])
    out = []
    for scale in (0, 0.5, 1, 3, 10, 30):
        estimates = coef + directions * scale
        mag = np.linalg.norm(estimates, axis=1)
        angles = np.sum(estimates * directions, axis=1) / mag
        gain = np.sum((estimates @ Z.T) ** 2, axis=1)
        # A screening check only. The visit-null rank and forecast are
        # more restrictive, and depend on the actual events.
        out.append(
            [
                scale,
                np.median(mag),
                np.sum(gain > 25),
                np.sum((gain > 25) & (angles > np.cos(np.radians(30)))),
                np.percentile(np.linalg.norm(coef, axis=1), 95),
                sigma,
            ]
        )
    return np.array(out)
