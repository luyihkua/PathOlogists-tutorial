"""Batch effect correction of the raw counts, for samples with a known batch.

Three methods, all written here in numpy; no R library is used.

'combat' (default): the algorithm of the function ComBat in sva (Johnson, Li, Rabinovic
2007, Biostatistics 8:118), step by step after its source code
  1. log2-CPM with TMM library sizes; zero counts are missing values
  2. linear model per gene: batch + condition; values standardized with the pooled SD
  3. mean and variance of every batch, shrunken by empirical Bayes: parametric (normal
     and inverse gamma prior) or non-parametric priors from all genes
  4. batch means and variances are removed, the values are scaled back and turned into
     counts, so that normalization and up/down states work as before
  Options as in sva: only the means, a reference batch that stays unchanged.

'factors': one factor per gene and batch, estimated without the zeros
  1. log2-CPM with TMM library sizes; zero counts are left out, as in the up/down model
  2. weighted linear model per gene: batch + condition (the model of limma's
     removeBatchEffect; Ritchie et al. 2015, Nucleic Acids Res 43:e47)
  3. the batch effects are shrunken towards 0 by empirical Bayes: strongly if they are
     uncertain, hardly if they are clear
  4. every count is divided by the factor of its gene and batch, and rounded

'combat_seq': the published ComBat-seq method (Zhang, Parmigiani, Johnson 2020, NAR
Genom Bioinform 2:lqaa078)
  1. dispersion of the counts within each batch (Cox-Reid adjusted profile
     likelihood); one common value for a batch with too few samples
  2. negative binomial model: log mean = library size + gene + batch + condition
  3. batch-free mean (without the batch term) and batch-free dispersion (mean of
     the batches)
  4. every count is replaced by the count with the same quantile in the
     batch-free distribution
  It also adjusts the spread, but can produce extreme values for genes that are off in
  part of the samples.

In all methods, whole numbers stay whole numbers, a count of 0 stays 0 and no other count
becomes 0.  The condition is part of the model, so differences between the conditions
are kept.  Genes for which batch and condition cannot be told apart stay as they are.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.special import betainc, gammaln

from .normalize import tmm_factors, voom_transform

METHODS = {
    'combat': 'ComBat',
    'factors': 'Factor per gene, zeros left out',
    'combat_seq': 'ComBat-seq',
}


@dataclass(eq=False)
class Corrected:
    counts: np.ndarray  # corrected counts, genes x samples
    column: str  # metadata column of the batch
    batch: list  # batch of every sample
    condition: list  # condition kept in the model, or []
    levels: list  # batches
    # batch effect, genes x batches (log2; nan: gene not corrected)
    factor: np.ndarray
    # genes x batches: change of the spread (ComBat), effect before shrinking, or dispersion (ComBat-seq)
    second: np.ndarray
    method: str  # see METHODS
    info: dict = field(default_factory=dict)
    # QC (PCA) before and after, for the pictures
    before: object = None
    after: object = None


def cross_table(batch, condition):
    """Samples per batch and condition."""
    b, i = np.unique(np.asarray(batch, str), return_inverse=True)
    c, j = np.unique(
        np.asarray(condition, str) if len(condition) else np.full(len(batch), 'all samples'),
        return_inverse=True,
    )
    T = np.zeros((len(b), len(c)), int)
    np.add.at(T, (i, j), 1)
    return [*map(str, b)], [*map(str, c)], T


def check(batch, condition, need=2):
    """Raise a ValueError if the batch effect cannot be separated from the condition."""
    b, c, T = cross_table(batch, condition)
    if len(b) < 2:
        raise ValueError('Batch correction needs at least two batches.')
    if len(b) > len(batch) / 2 and need > 1:
        raise ValueError(
            f'{len(b)} different batches for {len(batch)} samples: this column does not look like a'
            ' batch.'
        )
    few = [x for x, n in zip(b, T.sum(1)) if n < need]
    if few:
        raise ValueError(
            f'Batch {few[0]} has only one sample. Batch correction needs at least {need} samples'
            ' per batch.'
        )
    separable(batch, condition)
    return b, c, T


def separable(batch, condition, kept=True):
    """Raise a ValueError if batch and condition coincide. In the model
    log expression = gene + condition + batch + noise their columns are then linearly
    dependent, so every split of the difference between the two fits equally well.
    kept=False: the condition is not in the model, and its effect would be removed."""
    X = design(batch, condition)
    if np.linalg.matrix_rank(X) == X.shape[1]:
        return
    b, c, T = cross_table(batch, condition)
    t = '; '.join(
        f'{x}: ' + ', '.join(y for y, n in zip(c, T[i]) if n) for i, x in enumerate(b[:6])
    )
    raise ValueError(
        f'The batch cannot be separated from the condition ({t}'
        + ('; ...' if len(b) > 6 else '')
        + '). A difference can come from either of them, and the data cannot show which. '
        + (
            'No method can correct this.'
            if kept
            else 'Without the condition in the model, the correction would remove the difference'
            ' between the conditions as well.'
        )
        + ' Compare conditions within one batch, or sequence some samples of one condition, or a'
        ' reference sample, in every batch.'
    )


def design(batch, condition):
    """One column per batch, one per condition except the first."""
    b, i = np.unique(np.asarray(batch, str), return_inverse=True)
    X = np.eye(len(b))[i]
    if len(condition):
        c, j = np.unique(np.asarray(condition, str), return_inverse=True)
        X = np.hstack([X, np.eye(len(c))[j][:, 1:]])
    return X


def solve(A, b):
    """Solve many small symmetric systems at once (genes x p x p)."""
    return np.linalg.solve(A, b[..., None])[..., 0]


def connected(T):
    """Can the batches be compared? T: batches x conditions, True where a gene has
    reads. Yes if every batch is linked to every other one through shared conditions."""
    seen = np.zeros(len(T), bool)
    seen[0] = True
    for _ in range(len(T)):
        seen = (T & (T & seen[:, None]).any(0)).any(1) | seen
    return bool(seen.all())


def shrink(g, v):
    """Empirical Bayes for one batch: effects g with variance v get a normal prior;
    its mean and variance come from all genes. The common shift of all genes is a
    matter of the library size and is left to the normalization."""
    mean, var = np.median(g), max(g.var() - np.median(v), 1e-3)
    for _ in range(50):
        w = 1 / (v + var)
        mean = (w * g).sum() / w.sum()
        var = max((w * w * ((g - mean) ** 2 - v)).sum() / (w * w).sum(), 1e-4)
    return (g - mean) * var / (v + var)


def factors(Y, batch, condition=(), progress=None):
    """Method 'factors'. Returns counts, batch effect (log2, genes x batches), the
    effect before shrinking, and the genes that were corrected."""
    Y = np.asarray(Y, float)
    lev, bi = np.unique(np.asarray(batch, str), return_inverse=True)
    B = len(lev)
    ci = (
        np.unique(np.asarray(condition, str), return_inverse=True)[1]
        if len(condition)
        else np.zeros(Y.shape[1], int)
    )
    C = ci.max() + 1
    E = voom_transform(Y, Y.sum(0) * tmm_factors(Y))
    on = Y > 0
    # precision: counting noise plus a biological variance of 0.15
    W = np.where(on, 1 / (1 / np.maximum(Y, 1) + 0.15), 0)
    n = np.stack([on[:, bi == b].sum(1) for b in range(B)], 1)
    cell = np.stack([on[:, (bi == b) & (ci == c)].any(1) for b in range(B) for c in range(C)], 1)
    share = np.bincount(bi) / len(bi)
    K = np.eye(B) - share
    raw, V, s2, df = (
        np.full((len(Y), B), np.nan),
        np.full((len(Y), B), np.nan),
        np.zeros(len(Y)),
        np.zeros(len(Y)),
    )
    # genes with reads in the same batches and conditions
    for p in np.unique(cell, axis=0):
        T = p.reshape(B, C)
        k = np.where((cell == p).all(1) & (n >= 2).all(1))[0]
        if not len(k) or not connected(T):
            continue
        X = np.column_stack(
            [np.eye(B)[bi], *[(ci == c).astype(float) for c in np.where(T.any(0))[0][1:]]]
        )
        inv = np.linalg.inv(np.einsum('gs,si,sj->gij', W[k], X, X))
        beta = np.einsum('gij,gj->gi', inv, (W[k] * E[k]) @ X)
        df[k] = np.maximum(n[k].sum(1) - X.shape[1], 0)
        s2[k] = (W[k] * (E[k] - beta @ X.T) ** 2).sum(1) / np.maximum(df[k], 1)
        raw[k] = beta[:, :B] @ K.T
        V[k] = np.einsum('bi,gij,bj->gb', K, inv[:, :B, :B], K)
    keep = np.isfinite(raw[:, 0])
    if keep.sum() < 10:
        raise ValueError('Fewer than 10 genes have enough reads in every batch.')
    good = keep & (df >= 3)
    s0 = np.median(s2[good if good.any() else keep])
    V = V[keep] * ((df * s2 + 4 * s0) / (df + 4))[keep, None]
    G = np.full_like(raw, np.nan)
    G[keep] = np.column_stack([shrink(raw[keep, b], V[:, b]) for b in range(B)])
    out = Y.copy()
    out[keep] = np.where(
        on[keep], np.maximum(1, np.floor(Y[keep] * 2.0 ** -G[keep][:, bi] + 0.5)), 0
    )
    return out, G, raw, keep


def eb_parametric(Z, on, g, d, conv=1e-4):
    """ComBat, one batch: batch means g and variances d of the standardized values Z get a
    normal and an inverse gamma prior estimated from all genes; solved by iteration
    (aprior, bprior, postmean, postvar and it.sol of sva)."""
    m, t2 = g.mean(), g.var(ddof=1)
    dm, ds = d.mean(), d.var(ddof=1)
    a, b = (2 * ds + dm**2) / ds, (dm * ds + dm**3) / ds
    n = on.sum(1)
    u, v = g, d
    for _ in range(10000):
        x = (t2 * n * g + v * m) / (t2 * n + v)
        y = (0.5 * (on * (Z - x[:, None]) ** 2).sum(1) + b) / (n / 2 + a - 1)
        u0, v0, u, v = u, v, x, y
        with np.errstate(divide='ignore', invalid='ignore'):
            change = max(np.nanmax(abs(x - u0) / u0), np.nanmax(abs(y - v0) / v0))
        if change <= conv:
            break
    return u, v


def eb_nonparametric(Z, on, g, d, tick=lambda f: None):
    """ComBat, one batch: the prior is the set of means and variances of all other genes,
    weighted by how well they fit the values of a gene (int.eprior of sva). The weights
    are scaled by the largest one, so they cannot all become 0 with many samples."""
    n, s1, s2 = on.sum(1).astype(float), (on * Z).sum(1), (on * Z * Z).sum(1)
    u, v = np.empty_like(g), np.empty_like(d)
    off = d < 1e-12
    e = np.where(off, 1, d)
    lg = np.log(e)  # a variance of 0 has no weight, as in sva
    for i in range(0, len(g), 500):
        k = np.arange(i, min(i + 500, len(g)))
        L = -0.5 * (n[k, None] * lg + (s2[k, None] - 2 * s1[k, None] * g + n[k, None] * g * g) / e)
        L[:, off] = -np.inf
        L[np.arange(len(k)), k] = -np.inf
        L = np.exp(L - L.max(1, keepdims=True))
        w = L.sum(1)
        u[k], v[k] = L @ g / w, L @ d / w
        if tick((i + len(k)) / len(g)) is False:
            return None
    return u, v


def combat_log(
    E,
    on,
    batch,
    condition=(),
    parametric=True,
    mean_only=False,
    reference=None,
    tick=lambda f: None,
):
    """ComBat (Johnson, Li, Rabinovic 2007), as in the function ComBat of sva: E is a
    log expression matrix, on marks the values that are present. Returns the corrected
    matrix, batch means and variances (standardized scale, after shrinking), the pooled SD
    and the genes that were corrected; None after Cancel."""
    lev, bi = np.unique(np.asarray(batch, str), return_inverse=True)
    B = len(lev)
    ci = (
        np.unique(np.asarray(condition, str), return_inverse=True)[1]
        if len(condition)
        else np.zeros(E.shape[1], int)
    )
    C = ci.max() + 1
    E = np.where(on, E, 0.0)
    if reference not in (None, '') and str(reference) not in lev:
        raise ValueError(f'No batch {reference}. Batches: ' + ', '.join(lev))
    ref = int(np.where(lev == str(reference))[0][0]) if reference not in (None, '') else -1
    I = np.eye(B)[bi]
    if ref >= 0:
        I[:, ref] = 1
    n = np.stack([on[:, bi == b].sum(1) for b in range(B)], 1)
    cell = np.stack([on[:, (bi == b) & (ci == c)].any(1) for b in range(B) for c in range(C)], 1)
    share = np.bincount(bi) / len(bi)
    flat = np.zeros(len(E), bool)
    # no variance within a batch: not adjusted, as in sva
    for b in range(B):
        k = bi == b
        flat |= (
            np.where(on[:, k], E[:, k], -np.inf).max(1) - np.where(on[:, k], E[:, k], np.inf).min(1)
            <= 0
        )
    M, sd, keep = np.zeros_like(E), np.ones(len(E)), np.zeros(len(E), bool)
    full = bool(on[~flat].all())
    # genes with values in the same batches and conditions
    for p in np.unique(cell, axis=0):
        T = p.reshape(B, C)
        k = np.where((cell == p).all(1) & (n >= 2).all(1) & ~flat)[0]
        X = np.column_stack([I, *[(ci == c).astype(float) for c in np.where(T.any(0))[0][1:]]])
        k = k[n[k].sum(1) > X.shape[1]]
        if not len(k) or not connected(T):
            continue
        w = on[k].astype(float)
        beta = np.einsum('gij,gj->gi', np.linalg.inv(np.einsum('gs,si,sj->gij', w, X, X)), E[k] @ X)
        R = w * (E[k] - beta @ X.T)
        j = bi == ref if ref >= 0 else np.ones(len(bi), bool)
        R, q = R[:, j], w[:, j]
        m = q.sum(1)
        v = (
            (R * R).sum(1) / m
            if full
            else (q * (R - (R.sum(1) / m)[:, None]) ** 2).sum(1) / (m - 1)
        )
        M[k] = (beta[:, ref] if ref >= 0 else beta[:, :B] @ share)[:, None] + beta[:, B:] @ X[
            :, B:
        ].T
        ok = v > 1e-12
        sd[k[ok]] = np.sqrt(v[ok])
        keep[k[ok]] = True
    if keep.sum() < 10:
        raise ValueError('Fewer than 10 genes have enough reads in every batch.')
    o = on[keep]
    Z = np.where(o, (E[keep] - M[keep]) / sd[keep, None], 0.0)
    g = np.stack([Z[:, bi == b].sum(1) / n[keep, b] for b in range(B)], 1)
    d = np.ones_like(g)
    if not mean_only:
        d = np.stack(
            [
                (o[:, bi == b] * (Z[:, bi == b] - g[:, [b]]) ** 2).sum(1) / (n[keep, b] - 1)
                for b in range(B)
            ],
            1,
        )
    if ref >= 0:
        # the other batches as differences from the reference batch
        g = g - np.where(np.arange(B) == ref, 0, g[:, [ref]])
    gs, ds = np.zeros_like(g), np.ones_like(d)
    for b in range(B):
        if b == ref:
            continue
        k = bi == b
        if not parametric:
            r = eb_nonparametric(Z[:, k], o[:, k], g[:, b], d[:, b], lambda f: tick((b + f) / B))
            if r is None:
                return None
            gs[:, b], ds[:, b] = r
        elif mean_only:
            t2 = g[:, b].var(ddof=1)
            gs[:, b] = (t2 * g[:, b] + g[:, b].mean()) / (t2 + 1)
        else:
            gs[:, b], ds[:, b] = eb_parametric(Z[:, k], o[:, k], g[:, b], d[:, b])
    out = E.copy()
    out[keep] = (Z - gs[:, bi]) / np.sqrt(ds[:, bi]) * sd[keep, None] + M[keep]
    if ref >= 0:
        out[:, bi == ref] = E[:, bi == ref]
    return out, gs, ds, sd, keep


def combat(Y, batch, condition=(), progress=None, parametric=True, mean_only=False, reference=None):
    """Method 'combat': ComBat on the log2-CPM values of the counts (TMM library sizes);
    zero counts are treated as missing values, so they stay 0 and do not disturb the batch
    means. The result is turned back into counts. Returns counts, batch effect (log2,
    genes x batches, centered), change of the spread (SD ratio), corrected genes."""
    Y = np.asarray(Y, float)
    eff = Y.sum(0) * tmm_factors(Y)
    on = Y > 0
    r = combat_log(
        voom_transform(Y, eff),
        on,
        batch,
        condition,
        parametric,
        mean_only,
        reference,
        progress or (lambda f: None),
    )
    if r is None:
        return None
    X, g, d, sd, keep = r
    out = Y.copy()
    out[keep] = np.where(
        on[keep], np.maximum(1, np.floor(2.0 ** np.minimum(X[keep], 60) * (eff + 1) / 1e6)), 0
    )
    G, D = np.full((len(Y), g.shape[1]), np.nan), np.full((len(Y), g.shape[1]), np.nan)
    G[keep], D[keep] = g * sd[keep, None], np.sqrt(d)
    return out, G, D, keep


def group_means(Y, lib, groups, phi, start=None):
    """Negative binomial means when every sample belongs to one group. phi: one
    dispersion per gene. Returns the log rate, genes x groups."""
    G = groups.max() + 1
    out = np.full((len(Y), G), -np.inf)
    for g in range(G):
        k = groups == g
        y, n = Y[:, k], lib[k]
        s = y.sum(1)
        on = np.where(s > 0)[0]
        a = np.log(s[on] / n.sum()) if start is None else start[on, g].copy()
        act = np.arange(len(on))
        for _ in range(60):
            i = on[act]
            m = np.exp(a[act])[:, None] * n
            d = 1 + phi[i, None] * m
            step = ((y[i] - m) / d).sum(1) / (m / d).sum(1)
            step = np.clip(step, -2, 2)
            a[act] += step
            act = act[abs(step) > 1e-9]
            if not len(act):
                break
        out[on, g] = a
    return out


def profile_likelihood(Y, lib, groups, phi, start=None):
    """Cox-Reid adjusted profile log likelihood of the dispersion, one per gene."""
    a = group_means(Y, lib, groups, phi, start)
    m = np.exp(a)[:, groups] * lib
    r = 1 / phi[:, None]
    q = phi[:, None] * m
    with np.errstate(divide='ignore', invalid='ignore'):
        l = (
            gammaln(Y + r)
            - gammaln(r)
            - r * np.log1p(q)
            + np.where(Y > 0, Y * (np.log(q) - np.log1p(q)), 0)
        )
    w = m / (1 + q)
    adj = sum(np.log(np.maximum(w[:, groups == g].sum(1), 1e-10)) for g in range(groups.max() + 1))
    return l.sum(1) - adj / 2, a


GOLD = (np.sqrt(5) - 1) / 2


def centered(f, x, h, lo, hi):
    """Refine a maximum: the point with equal values h to the left and to the right.
    Unlike a comparison of nearly equal values, this does not depend on rounding."""
    for _ in range(4):
        u, v, w = f(x - h), f(x), f(x + h)
        c = u - 2 * v + w
        x = np.clip(
            np.where(c < 0, x + np.clip(h / 2 * (u - w) / np.where(c < 0, c, -1), -h, h), x), lo, hi
        )
    return x


def dispersions(Y, lib, groups, gene_wise):
    """Dispersion of every gene in one batch. The common value of the batch is used
    for genes with fewer than 5 reads, and for all genes if gene_wise is False."""
    k = Y.sum(1) >= 5
    Z = Y[k]
    one = np.ones(len(Z))
    a, b = 1e-3, 4**0.25
    warm = None

    def total(x):
        nonlocal warm
        l, warm = profile_likelihood(Z, lib, groups, one * x**4, warm)
        return l.sum()

    c, d = b - GOLD * (b - a), a + GOLD * (b - a)
    fc, fd = total(c), total(d)
    while b - a > 1e-4:
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - GOLD * (b - a)
            fc = total(c)
        else:
            a, c, fc = c, d, fd
            d = a + GOLD * (b - a)
            fd = total(d)
    common = float(centered(total, (a + b) / 2, 0.01, 0.012, 4**0.25)) ** 4
    out = np.full(len(Y), common)
    if not gene_wise or not len(Z):
        return out, common
    grid = np.linspace(-6, 6, 11)
    L = np.empty((len(Z), 11))
    warm = None
    for i, x in enumerate(grid):
        L[:, i], warm = profile_likelihood(Z, lib, groups, one * common * 2**x, warm)
    j = L.argmax(1)
    a, b = grid[np.maximum(j - 1, 0)], grid[np.minimum(j + 1, 10)]
    lo, hi = a, b
    f = lambda x: profile_likelihood(Z, lib, groups, common * 2**x, warm)[0]
    c, d = b - GOLD * (b - a), a + GOLD * (b - a)
    fc, fd = f(c), f(d)  # golden section between the neighbors of the best grid point
    for _ in range(12):
        l = fc > fd
        a, b = np.where(l, a, c), np.where(l, d, b)
        x = np.where(l, b - GOLD * (b - a), a + GOLD * (b - a))
        fx = f(x)
        c, d, fc, fd = (
            np.where(l, x, d),
            np.where(l, c, x),
            np.where(l, fx, fd),
            np.where(l, fc, fx),
        )
    x = centered(f, (a + b) / 2, 0.05, lo, hi)
    x = np.where(L.max(1) > f(x), grid[j], x)
    out[k] = common * 2**x
    return out, common


def fit_nb(Y, X, offset, phi):
    """Negative binomial regression of all genes at once (Fisher scoring with step
    halving). phi, offset: genes x samples or samples. Returns coefficients, means."""
    n, p = len(Y), X.shape[1]
    offset = np.broadcast_to(offset, Y.shape)
    beta = np.linalg.lstsq(X, (np.log(Y + 0.5) - offset).T, rcond=None)[0].T
    act = np.arange(n)

    def value(i, b):
        m = np.exp(np.clip(b @ X.T + offset[i], -60, 60))
        q = phi[i] * m
        return m, (Y[i] * (np.log(m) - np.log1p(q)) - np.log1p(q) / phi[i]).sum(1)

    mu, ll = value(act, beta)
    for _ in range(200):
        y, m, f = Y[act], mu[act], phi[act]
        d = 1 + f * m
        U = ((y - m) / d) @ X
        I = np.einsum('gs,si,sj->gij', m / d, X, X)
        I[:, range(p), range(p)] *= 1 + 1e-10
        I[:, range(p), range(p)] += 1e-12
        step = solve(I, U)
        size = abs(step).max(1, keepdims=True)
        step *= np.minimum(1, 3 / np.maximum(size, 1e-300))
        t = np.ones(len(act))
        todo = np.arange(len(act))
        old = ll[act].copy()
        for _ in range(30):
            i = act[todo]
            b = beta[i] + t[todo, None] * step[todo]
            m, l = value(i, b)
            ok = l >= old[todo] - 1e-9 * (1 + abs(old[todo]))
            beta[i[ok]], mu[i[ok]], ll[i[ok]] = b[ok], m[ok], l[ok]
            todo = todo[~ok]
            if not len(todo):
                break
            t[todo] /= 2
        gain = ll[act] - old
        act = act[
            (gain > 1e-9 * (1 + abs(old)))
            | (abs(step).max(1) > 1e-8)
            & ((gain > 1e-12 * (1 + abs(old))) | (abs(step).max(1) < 0.01))
        ]
        if not len(act):
            break
    return beta, mu


def nb_cdf(k, mu, phi):
    """P(count <= k)."""
    r = 1 / phi
    return np.where(k < 0, 0.0, betainc(r, np.maximum(k, 0) + 1, r / (r + mu)))


def nb_quantile(p, mu, phi, start):
    """Smallest count k with P(count <= k) >= p, searched from a starting value."""
    p = p * (1 - 1e-12)
    lo = np.full(p.shape, -1.0)
    hi = np.full(p.shape, np.inf)
    k = np.maximum(np.floor(start), 0)
    act = np.arange(len(p))
    r = 1 / phi
    for step in range(200):
        x, m, q, z = k[act], mu[act], phi[act], r[act]
        F = nb_cdf(x, m, q)
        ok = F >= p[act]
        hi[act] = np.where(ok, x, hi[act])
        lo[act] = np.where(ok, lo[act], x)
        act = act[hi[act] - lo[act] > 1]
        if not len(act):
            break
        x, m, z = k[act], mu[act], r[act]
        F = nb_cdf(x, m, phi[act])
        pm = np.exp(
            gammaln(x + z)
            - gammaln(z)
            - gammaln(x + 1)
            + z * np.log(z / (z + m))
            + x * np.log(m / (z + m))
        )
        d = np.clip((p[act] - F) / np.maximum(pm, 1e-300), -0.5 * x - 5, x + 5)
        new = x + np.where(d > 0, np.ceil(d), np.floor(d))
        a, b = lo[act], hi[act]
        bad = (new <= a) | (new >= b)
        mid = np.where(np.isinf(b), 2 * a + 2, np.floor((a + b) / 2))
        near = np.where(p[act] > F, a + 1, np.where(np.isinf(b), a + 1, b - 1))
        k[act] = np.where(bad, near if step % 2 == 0 else mid, new)
    return hi


def combat_seq(Y, batch, condition=(), progress=None):
    """Corrected counts. Returns counts, batch effect (log2, genes x batches),
    dispersions (genes x batches), the genes that were corrected and the common
    dispersion of each batch; None if progress returned False (Cancel)."""
    Y = np.asarray(Y, float)
    tick = progress or (lambda f: None)
    lev, bi = np.unique(np.asarray(batch, str), return_inverse=True)
    B = len(lev)
    con = (
        np.unique(np.asarray(condition, str), return_inverse=True)[1]
        if len(condition)
        else np.zeros(Y.shape[1], int)
    )
    C = con.max() + 1
    keep = np.all([(Y[:, bi == b] > 0).any(1) for b in range(B)], 0)
    Z = Y[keep]
    if not len(Z):
        raise ValueError('No gene has reads in every batch.')
    D = np.empty((len(Z), B))
    lib = Z.sum(0)
    common = []
    tick(0.02)
    for b in range(B):
        k = bi == b
        here = np.unique(con[k])
        enough = k.sum() > C and len(here) == C
        d, c = dispersions(Z[:, k], lib[k], con[k] if enough else np.zeros(k.sum(), int), enough)
        D[:, b] = d
        common.append(c)
        if tick(0.02 + 0.6 * (b + 1) / B) is False:
            return None
    X = design(batch, condition)
    phi = D[:, bi]
    mu = fit_nb(Z, X, np.log(lib), phi)[1]
    tick(0.72)
    prior = 1e-4 * lib / lib.mean()
    beta = fit_nb(Z + prior, X, np.log(lib + 2 * prior), phi)[0]
    go = tick(0.82)  # a trace of reads keeps the batch terms finite
    if go is False:
        return None
    share = np.bincount(bi) / len(bi)
    gamma = beta[:, :B] - (beta[:, :B] @ share)[:, None]
    free = mu * np.exp(-gamma[:, bi])
    q = np.broadcast_to(D.mean(1)[:, None], Z.shape)
    out = Z.copy()
    k = Z > 1
    p = nb_cdf(Z[k] - 1, mu[k], phi[k])
    far = p > 1 - 1e-4
    new = Z[k].copy()
    j = ~far
    new[j] = 1 + nb_quantile(p[j], free[k][j], q[k][j], Z[k][j] * np.exp(-gamma[:, bi][k][j]))
    out[k] = new
    tick(1)
    res = Y.copy()
    res[keep] = out
    G, P = np.full((len(Y), B), np.nan), np.full((len(Y), B), np.nan)
    G[keep] = gamma / np.log(2)
    P[keep] = D
    return res, G, P, keep, dict(zip(map(str, lev), common))


def explained(X, groups, top=500):
    """Share of the variance between the samples that a grouping explains, in the
    `top` most variable genes, and the share expected by chance."""
    v = X.var(1)
    o = np.argsort(-v, kind='stable')[:top]
    M = X[o] - X[o].mean(1, keepdims=True)
    g, i = np.unique(np.asarray(groups, str), return_inverse=True)
    s = sum((M[:, i == j].sum(1) ** 2 / (i == j).sum()).sum() for j in range(len(g)))
    return float(s / max((M * M).sum(), 1e-300)), (len(g) - 1) / (X.shape[1] - 1)
