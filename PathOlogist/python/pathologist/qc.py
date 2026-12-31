"""Quality control of the samples: similarity of their expression profiles,
principal components (PCA) and a table that points out unusual samples.

Input is the normalized expression (TMM + voom; a count of 0 is 0).
"""

import numpy as np
from scipy import stats
from scipy.special import betainc

SIMILARITY = {
    'pearson': 'Pearson correlation',
    'spearman': 'Spearman correlation',
    'distance': 'Euclidean distance',
}


class QC:
    """similarity (samples x samples), scores (samples x components), share
    (part of the variance per component), genes (rows used for the PCA), table
    (measures per sample), flags, links (metadata column against PC1-PC3)."""

    def __init__(self, **a):
        self.__dict__.update(a)


def similarity(X, how='pearson'):
    """Every sample against every other sample, over all genes with a read."""
    X = X[(X != 0).any(1)]
    if how == 'distance':
        g = X.T @ X
        d = np.diag(g)
        return np.sqrt(np.maximum(0, d[:, None] + d[None] - 2 * g))
    if how == 'spearman':
        X = stats.rankdata(X, axis=0)
    C = np.corrcoef(X.T)
    C = np.minimum(1, (C + C.T) / 2)
    np.fill_diagonal(C, 1)
    return C


def pca(X, top=500, scale=False):
    """Principal components of the samples from the `top` most variable genes.
    Genes are centered (scale: and divided by their standard deviation). The gene
    with the largest weight has a positive weight, which fixes the sign."""
    v = X.var(1, ddof=1)
    k = np.argsort(-v, kind='stable')[: int(top)]
    k = k[v[k] > 0]
    if X.shape[1] < 3 or len(k) < 3:
        raise ValueError('The PCA needs at least 3 samples and 3 genes that vary.')
    M = X[k] - X[k].mean(1, keepdims=True)
    if scale:
        M = M / np.sqrt(v[k])[:, None]
    W, s, V = np.linalg.svd(M, full_matrices=False)
    n = min(len(s), X.shape[1] - 1)
    W, s, V = W[:, :n], s[:n], V[:n]
    g = np.sign(W[np.argmax(np.round(np.abs(W), 10), 0), range(n)])
    return (V * s[:, None] * g[:, None]).T, s**2 / (s**2).sum(), k


def low(v, limit=3.0):
    """True where v is more than `limit` robust SD (1.4826 x MAD; if more than half of
    the values are equal, 1.2533 x mean deviation) below the median."""
    m = np.median(v)
    a = np.abs(v - m)
    d = 1.4826 * np.median(a) or 1.2533 * a.mean()
    return v < m - limit * d if d > 0 else np.zeros(len(v), bool)


def explained(y, values):
    """Share of a component that a metadata column explains (R squared) and its p
    value: groups for text, a straight line for numbers. None if not testable."""
    t = [str(x).strip() for x in values]
    ok = np.array([x not in ('', 'nan', 'NA') for x in t])

    def number(x):
        try:
            return float(x)
        except ValueError:
            return np.nan

    x = np.array([number(q) for q in t])
    y = np.asarray(y, float)[ok]
    u, g = np.unique(np.array(t)[ok], return_inverse=True)
    n = len(y)
    total = ((y - y.mean()) ** 2).sum() if n else 0
    line = n and np.isfinite(x[ok]).all() and len(u) > 5
    if n < 4 or len(u) < 2 or total == 0 or (not line and len(u) > n - 2):
        return None
    if line:
        r2 = np.corrcoef(x[ok], y)[0, 1] ** 2
        a, b = 1, n - 2
    else:
        r2 = 1 - sum(((y[g == i] - y[g == i].mean()) ** 2).sum() for i in range(len(u))) / total
        a, b = len(u) - 1, n - len(u)
    r2 = min(1.0, max(0.0, r2))
    return 'number' if line else f'{len(u)} groups', r2, float(betainc(b / 2, a / 2, 1 - r2))


def run(X, norm, cols, metadata=None, top=500, how='pearson', scale=False):
    """All checks. norm: normalize.normalize_counts; metadata: {column: values}."""
    S = similarity(X, how)
    P, share, genes = pca(X, top, scale)
    C = S if how != 'distance' else similarity(X)
    n = len(cols)
    r = np.array([np.median(np.delete(C[i], i)) for i in range(n)])
    found = (~norm.zero).sum(0)
    T = {
        'Library_size': norm.library.astype(float),
        'TMM_factor': norm.factors,
        'Genes_found': found.astype(float),
        'Zero_percent': 100 * norm.zero.mean(0),
        'Median_correlation': r,
    }
    F = [
        ('low library size', low(np.log2(norm.library))),
        ('few genes found', low(found.astype(float))),
        ('low correlation', low(r)),
    ]
    flags = ['; '.join(t for t, f in F if f[i]) for i in range(n)]
    L = [
        (c, i + 1, *e)
        for c, v in (metadata or {}).items()
        for i in range(min(3, P.shape[1]))
        for e in [explained(P[:, i], v)]
        if e
    ]
    return QC(
        similarity=S,
        how=how,
        scores=P,
        share=share,
        genes=genes,
        table=T,
        flags=flags,
        links=L,
        cols=list(cols),
        top=len(genes),
        scale=scale,
    )


def write_table(path, q):
    k = min(5, q.scores.shape[1])
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(['Sample', *q.table, *(f'PC{i + 1}' for i in range(k)), 'Check']) + '\n')
        for i, c in enumerate(q.cols):
            f.write(
                '\t'.join([
                    c,
                    *('%.6g' % v[i] for v in q.table.values()),
                    *('%.6g' % x for x in q.scores[i, :k]),
                    q.flags[i] or 'ok',
                ])
                + '\n'
            )
    p = path.with_name(path.stem + '_components.txt')
    with open(p, 'w', encoding='utf-8') as f:
        f.write(
            'Component\tVariance_percent\n'
            + ''.join(f'PC{i + 1}\t{100 * v:.6g}\n' for i, v in enumerate(q.share))
        )
    out = [path, p]
    if q.links:
        p = path.with_name(path.stem + '_metadata.txt')
        out.append(p)
        p.write_text(
            'Metadata\tComponent\tType\tR_squared\tP_value\n'
            + ''.join(f'{c}\tPC{i}\t{t}\t{r:.6g}\t{v:.4e}\n' for c, i, t, r, v in q.links),
            encoding='utf-8',
        )
    return out
