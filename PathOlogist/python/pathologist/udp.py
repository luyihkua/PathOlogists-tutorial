"""Up/Down probabilities (UDP) for normalized expression (see normalize.py).

The two gamma distributions (gamma2.py) describe the samples in which the gene
was found.  A value of 0 (no read) is not part of the fit and gets UDP 0.
"""

import numpy as np

from . import gamma2, parallel


def _job(args):
    """Blocks of rows that all have the same number of non-zero samples."""
    out = []
    for Y, idx, cfg, offset in args:
        out.append(gamma2.udp_block(Y, cfg, idx, offset))
    return out


def udp_calc(X, cfg=None, offset=0.0, n_jobs=None, progress=None):
    """UDP for a genes x samples matrix in which 0 means "no read".

    Returns (udp, fits), or None if cancelled.  fits: per-gene arrays with the
    call (gamma2.STATUS), overlap, BIC and AIC values, gamma parameters and
    the number of samples with a zero count.
    """
    X = np.asarray(X, float)
    cfg = cfg or gamma2.Settings()
    m, n = X.shape
    if (X < 0).any():
        raise ValueError(
            'Expression values must be 0 (no read) or positive: use normalize.normalize_counts.'
        )
    pos = X != 0
    k = pos.sum(1)
    order = np.lexsort((np.arange(m), k))
    order = order[k[order] > 0]  # NaN counts as non-zero
    U = np.zeros((m, n))
    T = gamma2.udp_block(np.full((m, 1), np.nan), cfg)[1]
    T['status'][k == 0] = 5
    T['zeros'] = n - k
    blocks = []
    for v in np.unique(k[order]):
        r = order[k[order] == v]
        blocks += [r[s : s + 250] for s in range(0, len(r), 250)]
    size = max(50, min(500, len(order) // (4 * parallel.workers(n_jobs)) or 1))
    jobs, cur, c = [], [], 0
    # pack small blocks into jobs of similar size
    for b in blocks:
        cur.append(b)
        c += len(b)
        if c >= size:
            jobs.append(cur)
            cur, c = [], 0
    if cur:
        jobs.append(cur)
    res = parallel.run(
        _job,
        [[(X[b][pos[b]].reshape(len(b), -1), b, cfg, offset) for b in j] for j in jobs],
        n_jobs,
        progress,
    )
    if res is None:
        return None
    for j, q in zip(jobs, res):
        for b, (u, t) in zip(j, q):
            V = np.zeros((len(b), n))
            V[pos[b]] = u.ravel()
            U[b] = V
            for c in t:
                T[c][b] = t[c]
    return U, T


def percentile(X):
    """PUD_calc ("Percentile" button of UDP_gui): min-max scaling per gene; 0 stays 0."""
    X = np.asarray(X, float)
    lo = X.min(1, keepdims=True)
    d = X.max(1, keepdims=True) - lo
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(X == 0, 0.0, np.where(d == 0, 0.5, (X - lo) / d))
