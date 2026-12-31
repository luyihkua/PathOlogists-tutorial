"""Differential gene expression between two groups. The algorithm and the
workflow are those of limma-voom, written here in numpy; no R library is used.
The right column names the limma or edgeR step that each function carries out:

  voom_weights     voom             log2-CPM values and their weights
  linear_model     lmFit            weighted linear model per gene
  empirical_bayes  eBayes           moderated t, p value and B statistic
  deg              topTable         ranking, Benjamini-Hochberg

The genes and the library sizes come from the normalization step (normalize.py): TMM
normalization of all genes, then the gene filter on the normalized counts, then the voom
transformation of the genes that are left. The values tested here are the same as in the
sample QC and the gene heatmap. As in limma, voom gets the counts together with the
normalized library sizes, because its weights need the size of the counts.

References: Law et al. 2014, Genome Biol 15:R29; Smyth 2004, Stat Appl Genet
Mol Biol 3:3; Ritchie et al. 2015, Nucleic Acids Res 43:e47.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy import stats
from scipy.special import digamma, polygamma

from .analysis import benjamini_hochberg, write_table
from .data import GENE_HEAD
from .normalize import voom_transform


@dataclass
class DEG:
    """One comparison. Rows are the genes that passed the filter, best first."""

    # gene (row name of the count matrix)
    names: list
    symbols: list
    entrez: list
    # logFC, AveExpr, t, P.Value, adj.P.Val, B, means
    columns: dict
    rows: np.ndarray  # row in the count matrix
    # values used in the test, genes x samples
    E: np.ndarray
    group: np.ndarray  # 1 = first group, 2 = reference
    group_names: tuple
    samples: list
    # voom mean-variance trend, for the plot
    trend: dict
    info: dict = field(default_factory=dict)
    lfc: float = 1.0
    fdr: float = 0.05
    # names in the file, and the gene columns of the table (data.GENE_HEAD)
    third: list = None
    annot: list = None

    def direction(self):
        """'up', 'down' or '' with the chosen cut-offs (first group against reference)."""
        f, q = self.columns['logFC'], self.columns['adj.P.Val']
        s = q < self.fdr
        return np.where(
            s & (f >= self.lfc) & (f > 0),
            'up',
            np.where(s & (f <= -self.lfc) & (f < 0), 'down', ''),
        )

    def label(self, i):
        return self.symbols[i] or self.names[i]


def lowess(x, y, f, steps=3):
    """R's lowess() (Cleveland's clowess with delta = 1% of the range). Returns
    x in increasing order and the fitted values."""
    o = np.argsort(x, kind='stable')
    x, y = np.asarray(x, float)[o], np.asarray(y, float)[o]
    n = len(x)
    if n < 2:
        return x, y.copy()
    ns = max(2, min(n, int(f * n + 1e-7)))
    span = x[-1] - x[0]
    delta = 0.01 * span
    ys, rw = np.zeros(n), np.ones(n)
    for step in range(steps + 1):
        # a..b: window of the ns nearest points
        a, b, last, i = 0, ns - 1, -1, 0
        while True:
            while b < n - 1 and x[i] - x[a] > x[b + 1] - x[i]:
                a += 1
                b += 1
            h = max(x[i] - x[a], x[b] - x[i])
            e = max(b + 1, int(np.searchsorted(x, x[i] + 0.999 * h, 'right')))
            xx = x[a:e]
            r = abs(xx - x[i])
            w = np.where(
                r <= 0.999 * h,
                np.where(r <= 0.001 * h, 1, (1 - (r / h if h > 0 else 0 * r) ** 3) ** 3),
                0,
            )
            if step:
                w = w * rw[a:e]
            s = w.sum()
            if s <= 0:
                ys[i] = y[i]
            else:
                w = w / s
                if h > 0:
                    m = (w * xx).sum()
                    c = (w * (xx - m) ** 2).sum()
                    if np.sqrt(c) > 0.001 * span:
                        w = w * ((x[i] - m) / c * (xx - m) + 1)
                ys[i] = (w * y[a:e]).sum()
            if last < i - 1:  # points in between: straight line
                j = np.arange(last + 1, i)
                q = (x[j] - x[last]) / (x[i] - x[last])
                ys[j] = q * ys[i] + (1 - q) * ys[last]
            last = i
            cut = x[last] + delta
            i = last + 1
            while i < n and x[i] <= cut:
                if x[i] == x[last]:
                    ys[i] = ys[last]
                    last = i
                i += 1
            i = max(last + 1, i - 1)
            if last >= n - 1:
                break
        res = y - ys
        r = abs(res)
        if step == steps:
            break
        q = np.sort(r)
        cmad = 3 * (q[n // 2] + q[n - n // 2 - 1]) if n % 2 == 0 else 6 * q[n // 2]
        if cmad < 1e-7 * r.mean():
            break
        rw = np.where(
            r <= 0.001 * cmad, 1, np.where(r <= 0.999 * cmad, (1 - (r / cmad) ** 2) ** 2, 0)
        )
    return x, ys


def batch_design(group, batch):
    """Two columns for the groups, one per batch except the first. None if all
    samples are of one batch."""
    u, i = np.unique(np.asarray(batch, str), return_inverse=True)
    if len(u) < 2:
        return None
    X = np.column_stack([group == 1, group == 2, np.eye(len(u))[i][:, 1:]]).astype(float)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError(
            'Batch and group cannot be separated: the two groups share no batch. Compare without'
            ' the batch and read the result as group plus batch.'
        )
    if len(X) - X.shape[1] < 1:
        raise ValueError(f'{len(u)} batches are too many for {len(group)} samples.')
    return X


def linear_model(E, group, W=None, X=None):
    """limma::lmFit for two groups: difference (group 1 - group 2), its unscaled
    standard deviation, residual standard deviation and degrees of freedom.
    X: design with the batch (batch_design); then the difference is the one
    within the batches."""
    if X is not None:
        W = np.ones(E.shape) if W is None else W
        p = X.shape[1]
        V = np.linalg.inv(np.einsum('gs,si,sj->gij', W, X, X))
        beta = np.einsum('gij,gj->gi', V, (W * E) @ X)
        fitted = beta @ X.T
        df = E.shape[1] - p
        c = np.hstack([np.zeros((len(E), 1)), beta[:, 2:]])
        k = np.where(X[:, 2:].any(1), X[:, 2:].argmax(1) + 1, 0)
        return dict(
            diff=beta[:, 0] - beta[:, 1],
            unscaled=np.sqrt(V[:, 0, 0] + V[:, 1, 1] - 2 * V[:, 0, 1]),
            sigma=np.sqrt((W * (E - fitted) ** 2).sum(1) / df),
            df=df,
            fitted=fitted,
            batch=(c - c.mean(1, keepdims=True))[:, k],
        )
    a, b = group == 1, group == 2
    W = np.ones(E.shape) if W is None else W
    sa, sb = W[:, a].sum(1), W[:, b].sum(1)
    ma, mb = (W[:, a] * E[:, a]).sum(1) / sa, (W[:, b] * E[:, b]).sum(1) / sb
    R = E - np.where(a, ma[:, None], mb[:, None])
    df = E.shape[1] - 2
    return dict(
        diff=ma - mb,
        mean1=ma,
        mean2=mb,
        unscaled=np.sqrt(1 / sa + 1 / sb),
        sigma=np.sqrt((W * R * R).sum(1) / df),
        df=df,
    )


def voom_weights(Y, effective, group, span=None, X=None):
    """limma::voom: log2-CPM, precision weights and the mean-variance trend.
    span=None: chosen from the number of genes (limma 3.66 and later);
    span=0.5: the fixed value of earlier versions."""
    E = voom_transform(Y, effective)
    f = linear_model(E, group, X=X)
    n = len(Y)
    if span is None:
        span = min(0.3 + 0.7 * (50 / n) ** (1 / 3), 1)  # limma::chooseLowessSpan
    k = (Y != 0).any(1)
    shift = np.log2(effective + 1).mean() - np.log2(1e6)
    sx, sy = (E.mean(1) + shift)[k], np.sqrt(f['sigma'])[k]
    lx, ly = lowess(sx, sy, span)
    u, at = np.unique(lx, return_inverse=True)
    v = np.bincount(at, ly) / np.bincount(at)  # ties: mean
    fitted = (
        f['fitted']
        if X is not None
        else np.where(group == 1, f['mean1'][:, None], f['mean2'][:, None])
    )
    logcount = np.log2(1e-6 * 2.0**fitted * (effective + 1))
    return E, 1 / np.interp(logcount, u, v) ** 4, dict(x=sx, y=sy, line_x=u, line_y=v, span=span)


def trigamma_inverse(x):
    """limma::trigammaInverse, for one value."""
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        t = polygamma(1, y)
        d = t * (1 - t / x) / polygamma(2, y)
        y += d
        if -d / y < 1e-8:
            break
    return float(y)


def empirical_bayes(fit, proportion=0.01, limits=(0.1, 4)):
    """limma::eBayes: prior variance and degrees of freedom, moderated t
    statistics, p values and B statistic (log odds of differential expression)."""
    df, s2 = fit['df'], fit['sigma'] ** 2
    m = np.median(s2)
    x = np.maximum(s2, 1e-5 * (m if m > 0 else 1))
    shift = lambda v: np.log(v) - digamma(v)
    n = len(x)
    e = np.log(x) + shift(df / 2)
    var = e.var(ddof=1) - polygamma(1, df / 2)
    if var > 0:
        d0 = 2 * trigamma_inverse(var)
        s0 = np.exp(e.mean() - shift(d0 / 2))
        post = (df * s2 + d0 * s0) / (df + d0)
    else:
        d0, s0 = np.inf, x.mean()
        post = np.full(n, s0)
    un = fit['unscaled']
    t = fit['diff'] / un / np.sqrt(post)
    total = min(df + d0, df * n)
    p = 2 * stats.t.sf(abs(t), total)
    k = int(np.ceil(proportion / 2 * n))
    q = max(k / n, proportion)
    o = np.argsort(-abs(t), kind='stable')[:k]
    T, v1 = abs(t[o]), un[o] ** 2
    p0 = 2 * stats.t.sf(T, total)
    target = ((np.arange(1, k + 1) - 0.5) / n - (1 - q) * p0) / q
    v0 = np.zeros(k)
    g = target > p0  # limma:::tmixture.vector
    v0[g] = v1[g] * ((T[g] / stats.t.isf(target[g] / 2, total)) ** 2 - 1)
    v0 = np.clip(v0, limits[0] ** 2 / s0, limits[1] ** 2 / s0).mean()
    r = (un**2 + v0) / un**2
    kernel = (
        t**2 * (1 - 1 / r) / 2
        if d0 > 1e6
        else (1 + total) / 2 * np.log((t**2 + total) / (t**2 / r + total))
    )
    return dict(
        t=t,
        p=p,
        B=np.log(proportion / (1 - proportion)) - np.log(r) / 2 + kernel,
        df_prior=float(d0),
        s2_prior=float(s0),
        df_total=float(total),
    )


def deg(
    Y,
    effective,
    group,
    rows,
    names,
    symbols,
    entrez,
    samples,
    group_names=('1', '2'),
    span=None,
    keep_zero=False,
    lfc=1.0,
    fdr=0.05,
    batch=None,
    offset=0.0,
):
    """Compare two groups. Y: raw counts of the samples of both groups, only the genes that
    passed the gene filter; rows: their positions in the count matrix; effective: library
    size x TMM factor of every sample; group: 1 or 2 per sample; logFC is group 1 minus
    group 2.

    keep_zero=False: the values limma uses (a zero count is 0 reads; voom adds
    0.5 before the logarithm).  keep_zero=True: zero counts enter the linear
    model as 0 on the scale of the program's normalized matrix (its offset is needed); this
    departs from limma and enlarges the differences of genes that are off.

    batch: batch of every sample; it enters the linear model, so the groups are
    compared within the batches. The values kept for the pictures are shown
    without the batch effect."""
    Y, group, eff = np.asarray(Y, float), np.asarray(group, int), np.asarray(effective, float)
    if min((group == 1).sum(), (group == 2).sum()) < 2:
        raise ValueError('Differential expression needs at least 2 samples in each group.')
    k = (Y > 0).any(1)  # no read in any of the compared samples: nothing to test
    if k.sum() < 10:
        raise ValueError(f'Only {int(k.sum())} genes can be tested.')
    X = None if batch is None else batch_design(group, batch)
    rows = np.asarray(rows, int)[k]
    Z = Y[k]
    E, W, trend = voom_weights(Z, eff, group, span, X)
    if keep_zero:
        E = np.where(Z == 0, 0.0, E + offset)
    fit = linear_model(E, group, W, X)
    b = empirical_bayes(fit)
    q = benjamini_hochberg(b['p'], np.zeros(len(E)))
    o = np.lexsort((-abs(b['t']), b['p']))
    E = E - fit['batch'] if X is not None else E
    raw = lambda g: E[:, group == g].mean(1)
    rows = rows[o]
    C = {
        'logFC': fit['diff'],
        'AveExpr': E.mean(1),
        't': b['t'],
        'P.Value': b['p'],
        'adj.P.Val': q,
        'B': b['B'],
        'Mean_group1': raw(1),
        'Mean_group2': raw(2),
    }
    return DEG(
        [names[i] for i in rows],
        [symbols[i] for i in rows],
        [entrez[i] for i in rows],
        {a: v[o] for a, v in C.items()},
        rows,
        E[o],
        group,
        tuple(group_names),
        list(samples),
        trend,
        dict(
            genes_tested=len(rows),
            genes_filtered=int(len(names) - len(rows)),
            df_prior=b['df_prior'],
            s2_prior=b['s2_prior'],
            span=trend['span'],
            zeros='kept at 0' if keep_zero else 'as limma',
            batch='in the model' if X is not None else 'not used',
        ),
        lfc,
        fdr,
    )


# columns of the table and where they come from
DEG_HEAD = {
    'AveExp': 'AveExpr',
    'log2FC': 'logFC',
    'stats': 't',
    'p_value': 'P.Value',
    'p_adj': 'adj.P.Val',
}


def deg_table(d):
    """Column names and rows, best gene first: chromosome, Ensembl ID, Entrez ID, symbol and
    description, average expression (log2-CPM), log2 fold change, moderated t, p value and
    adjusted p value (Benjamini-Hochberg)."""
    V = [d.columns[k] for k in DEG_HEAD.values()]
    G = d.annot or [('', '', e, y or n, '') for n, e, y in zip(d.names, d.entrez, d.symbols)]
    return [*GENE_HEAD, *DEG_HEAD], [[*g, *(float(v[i]) for v in V)] for i, g in enumerate(G)]


def write_deg(path, d):
    """The full table, best gene first, and <name>_samples.txt with the groups."""
    side = path.with_name(path.stem + '_samples.txt')
    write_table(path, *deg_table(d))
    side.write_text(
        'Sample\tGroup\tRole\n'
        + ''.join(
            f'{s}\t{d.group_names[g - 1]}\t{("compared", "reference")[g - 1]}\n'
            for s, g in zip(d.samples, d.group)
        ),
        encoding='utf-8',
    )
    return [path, side]
