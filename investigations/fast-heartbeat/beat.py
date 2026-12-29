"""Can stable nearby tones mimic a change? Sector vector fits include actual gaps."""

import numpy as np
from waves import profile, SEASONS
from ground import F25, design


def vectors(d):
    # Map any possible sinusoid through the actual two-quadrature sector estimator.
    times, amp, operator = [], [], []
    for s in np.unique(d[:, 3]):
        a = profile(d[d[:, 3] == s], order=2)
        times.append(a["t"])
        operator.append(np.linalg.pinv(a["X"])[-2:] * a["w"])
        amp.extend(a["b"])
    return times, np.array(amp), operator


def beat(d):
    t, y, H = vectors(d)
    freq = F25 + np.linspace(-0.006, 0.006, 241)
    # Batch normal equations for all separated frequency pairs, with equal sector weights.
    A = np.vstack([op @ design(u, freq) for op, u in zip(H, t)])
    n = len(freq)
    i, j = np.triu_indices(n, 1)
    ix = np.c_[i, n + i, j, n + j]
    single = np.stack([np.arange(n), np.arange(n) + n], axis=1)

    def score(X, Y, indices):
        gram = X.T @ X
        proj = X.T @ Y
        beta = np.linalg.solve(
            gram[indices[:, :, None], indices[:, None, :]], proj[indices][:, :, None]
        )[:, :, 0]
        sse = Y @ Y - np.sum(beta * proj[indices], axis=1)
        return sse, beta

    out = []
    for indices in (single, ix):
        costs, b = score(A, y, indices)
        j = np.argmin(costs)
        ntrain = sum(len(s) for s in SEASONS[:2]) * 2
        train, bb = score(A[:ntrain], y[:ntrain], indices)
        k = np.argmin(train)
        residual = y[ntrain:] - A[ntrain:, indices[k]] @ bb[k]
        out.append(
            dict(
                freq=freq[indices[j, ::2]],
                amplitudes=np.linalg.norm(b[j].reshape(-1, 2), axis=1),
                sse=costs[j],
                train_freq=freq[indices[k, ::2]],
                late_sse=residual @ residual,
            )
        )
    v = y.reshape(-1, 2)
    groups = np.split(v, np.cumsum(list(map(len, SEASONS)))[:-1])
    seasonal = sum(((g - g.mean(0)) ** 2).sum() for g in groups)
    return out, seasonal, y[ntrain:] @ y[ntrain:]
