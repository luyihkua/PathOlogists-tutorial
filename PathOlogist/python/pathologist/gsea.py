"""Gene set enrichment analysis (GSEA) of a ranked gene list. The algorithm and
the workflow are those of clusterProfiler, which uses the multilevel method of
Korotkevich et al. 2021 (fgsea); written here in numpy, no R library is used:

  1. the statistic is scaled to whole numbers and the enrichment score (ES) is
     the largest deviation of the running sum (exponent 1);
  2. 1,000 random gene sets per set size give the normalized score (NES) and a
     first p value;
  3. sets with small p values are refined by adaptive multilevel splitting
     (101 random sets per level), down to p = 1e-10;
  4. Benjamini-Hochberg adjusted p values, q values, leading edge.

Random numbers come from the Mersenne Twister with the session's seed, drawn in
the same order as in po_gsea.m.  Every set size has its own stream, so results
do not depend on the number of workers.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.special import digamma, polygamma
from scipy.stats import beta

from . import parallel
from .analysis import benjamini_hochberg

RANKINGS = {
    't': 'Moderated t statistic (limma)',
    'logFC': 'log2 fold change',
    'signed_p': 'sign(log2FC) x -log10(p value)',
}
SAMPLES, SIMPLE = 101, 1000


@dataclass
class GSEA:
    # gene sets, in the order of the table
    names: list
    # setSize, enrichmentScore, NES, pvalue, p.adjust, qvalue, rank, Count, GeneRatio
    columns: dict
    leading: list  # 'tags=..%, list=..%, signal=..%'
    # positions of the core genes in the ranked list
    core: list
    members: list  # positions of all genes of the set
    stats: np.ndarray  # ranked statistic, decreasing
    genes: list  # gene IDs of the ranked list
    symbols: list
    info: dict = field(default_factory=dict)

    def top(self, sign, n=20, by='NES'):
        """Rows of the n strongest activated (sign 1) or suppressed (-1) sets,
        without a significance limit. by: 'NES' or 'pvalue'."""
        s = self.columns['NES']
        i = np.where(s > 0 if sign > 0 else s < 0)[0]
        key = (-abs(s[i]),) if by == 'NES' else (-abs(s[i]), self.columns['pvalue'][i])
        return i[np.lexsort(key)][:n]


def _rng(seed, size):
    """Mersenne Twister, the same stream as MATLAB's RandStream('mt19937ar')."""
    s = (int(seed) * 1009 + int(size)) % (2**32 - 1) or 5489
    return np.random.RandomState(s)


def _draw(R, n, k, m):
    """m random sets of k different positions out of n, sorted (rows)."""
    X = np.sort((R.random_sample((m, k)) * n).astype(np.int64), 1)
    while True:
        d = np.zeros(X.shape, bool)
        d[:, 1:] = X[:, 1:] == X[:, :-1]
        c = int(d.sum())
        if c == 0:
            return X
        X[d] = (R.random_sample(c) * n).astype(np.int64)
        X.sort(1)  # repeated positions are drawn again


def _scores(X, r, n):
    """Largest and smallest value of the running sum for every row of positions."""
    k = X.shape[1]
    w = np.cumsum(r[X], 1)
    total = np.maximum(w[:, -1:], 1)
    miss = (X - np.arange(k)) / (n - k)
    hit = w / total
    return np.maximum((hit - miss).max(1), 0), np.minimum((hit - r[X] / total - miss).min(1), 0)


def _positive(X, r, n, k):
    w = np.cumsum(r[X], 1)
    return np.maximum((w / np.maximum(w[:, -1:], 1) - (X - np.arange(k)) / (n - k)).max(1), 0)


def _es(X, r, n):
    a, b = _scores(X, r, n)
    return np.where(a >= -b, a, b)


class _Ruler:
    """Adaptive multilevel splitting for one set size ."""

    def __init__(self, r, k, R, target, eps):
        n = len(r)
        S = SAMPLES
        self.levels = []
        self.bad = False
        key = np.floor(R.random_sample(n) * 2**32)
        X = _draw(R, n, k, S)
        X = self.split(X, r, n, key, R)
        if X is None:
            self.bad = True
            return
        logp, steps = 0.0, max(1, int(k * 0.1))
        # accepted moves: 2 * samples * size / 2
        need = S * k
        while self.levels[-1]['bound'][0] < target:
            logp += digamma(len(self.levels[-1]['high'][0]) + 1) - digamma(S + 1)
            if eps and logp < np.log(eps):
                break
            b, h = self.levels[-1]['bound']
            H = key[X].sum(1)
            moved = rounds = 0
            while moved < need:
                for _ in range(steps):
                    moved += self.move(X, H, r, n, k, key, b, h, R)
                rounds += 1
            for _ in range(rounds * steps):
                self.move(X, H, r, n, k, key, b, h, R)
            X = self.split(X, r, n, key, R)
            if X is None:
                self.bad = True
                break

    @staticmethod
    def move(X, H, r, n, k, key, b, h, R):
        """Replace one gene per set; keep the change if the score stays above the bound."""
        u = R.random_sample((2, len(X)))
        i, new = (u[0] * k).astype(np.int64), (u[1] * n).astype(np.int64)
        a = np.arange(len(X))
        old = X[a, i]
        there = (X == new[:, None]).any(1)
        Q = X.copy()
        Q[a, i] = np.where(there, old, new)
        Q.sort(1)
        e = _positive(Q, r, n, k)
        g = H - key[old] + key[new]
        ok = ~there & ((e > b) | ((e == b) & (g > h)))
        X[ok] = Q[ok]
        H[ok] = g[ok]
        return int(ok.sum() + (there & (new == old)).sum())

    def split(self, X, r, n, key, R):
        """Upper half of the sets survives; the lower half is replaced by copies."""
        S = len(X)
        e = _positive(X, r, n, X.shape[1])
        h = key[X].sum(1)
        pos = _es(X, r, n) >= 0
        o = np.lexsort((h, e))
        e, h, pos = e[o], h[o], pos[o]
        c = S // 2
        s = int(np.argmax((e > e[c]) | ((e == e[c]) & (h >= h[c]))))
        if s == 0:
            while s < S and e[s] == e[0] and h[s] == h[0]:
                s += 1
        if s == S:
            return None
        self.levels.append(
            dict(
                bound=(e[s - 1], h[s - 1]),
                low=(e[:s], h[:s], pos[:s]),
                high=(e[s:], h[s:], pos[s:]),
            )
        )
        j = (R.random_sample(s) * (S - s)).astype(np.int64) + s
        return X[np.r_[o[j], o[s:]]]

    def pvalue(self, es):
        if self.bad:
            return np.nan
        logp = 0.0
        S = SAMPLES
        for v in self.levels:
            if es <= v['bound'][0]:  # the observed score has hash 0
                c = int(v['high'][2].sum() + (v['low'][2] & (v['low'][0] >= es)).sum())
                return float(np.exp(logp + digamma(max(c, 1)) - digamma(S + 1)))
            logp += digamma(len(v['high'][0]) + 1) - digamma(S + 1)
        e, _, pos = self.levels[-1]['high']
        c = int((pos & (e >= es)).sum())
        return float(np.exp(logp + digamma(max(c, 1)) - digamma(len(e) + 1)))


def _simple_error(more, m):
    lo = np.log2(beta.ppf(0.025, more, m - more + 1)) if more > 0 else -np.inf
    hi = np.log2(beta.ppf(0.975, more + 1, m - more)) if more < m else 0.0
    c = np.log2((more + 1) / (m + 1))
    return 0.5 * max(c - lo, hi - c)


def _multi_error(p):
    return np.sqrt(
        np.floor(-np.log2(p) + 1) * (polygamma(1, (SAMPLES + 1) / 2) - polygamma(1, SAMPLES + 1))
    ) / np.log(2)


def _size_group(args):
    """All gene sets of one size: NES and p value for each observed score."""
    r, k, es, seed, eps = args
    n = len(r)
    R = _rng(seed, k)
    null = _es(_draw(R, n, k, SIMPLE), r, n)
    up = null >= 0
    nu, nd = int(up.sum()), int((~up).sum())
    mu, md = (null[up].mean() if nu else np.nan), (null[~up].mean() if nd else np.nan)
    out, todo = [], []
    for j, s in enumerate(es):
        ge, le = int((null >= s).sum()), int((null <= s).sum())
        side = nu if s >= 0 else nd
        more = ge if s > 0 else le
        if side < 0.01 * SIMPLE:
            out.append([np.nan, np.nan])
            continue
        out.append([s / (mu if s > 0 else abs(md)), min((1 + le) / (1 + nd), (1 + ge) / (1 + nu))])
        if _multi_error((more + 1) / (SIMPLE + 1)) < _simple_error(more, SIMPLE):
            todo.append((j, (side + 1) / (SIMPLE + 1)))
    for sign in (1, -1):
        w = [(j, d) for j, d in todo if (es[j] >= 0) == (sign > 0)]
        if w:
            q = _Ruler(r if sign > 0 else r[::-1], k, R, max(abs(es[j]) for j, _ in w), eps)
            for j, d in w:
                p = q.pvalue(abs(es[j]))
                out[j][1] = p if np.isnan(p) else max(eps, min(1, p / d))
    return out


def qvalues(p):
    """qvalue::qvalue(p, lambda = 0.05), as clusterProfiler; nan if it cannot be estimated."""
    pi0 = min(1, (p >= 0.05).mean() / 0.95) if len(p) else 0
    if pi0 <= 0:
        return np.full(len(p), np.nan)
    m = len(p)
    o = np.argsort(-p, kind='stable')
    q = np.empty(m)
    q[o] = pi0 * np.minimum(1, np.minimum.accumulate(p[o] * m / np.arange(m, 0, -1)))
    return q


def run(
    stat,
    genes,
    symbols,
    names,
    sets,
    min_size=10,
    max_size=500,
    eps=1e-10,
    seed=0,
    n_jobs=None,
    progress=None,
):
    """Ranked list (any order) against gene sets (sets of gene IDs)."""
    stat = np.asarray(stat, float)
    ok = np.isfinite(stat)
    o = np.where(ok)[0]
    o = o[np.argsort(-stat[o], kind='stable')]
    v = stat[o]
    genes = [genes[i] for i in o]
    symbols = [symbols[i] for i in o]
    n = len(v)
    at = {g: i for i, g in enumerate(genes)}
    if n < 20 or not v.any():
        raise ValueError('The ranked gene list is too short, or all values are 0.')
    a = abs(v)
    c = 2**30 / a.sum()
    r = np.round(a * (np.floor(c) if c >= 1 else c))
    M, keep = [], []
    for nm, g in zip(names, sets):
        x = np.array(sorted({at[y] for y in g if y in at}), np.int64)
        if min_size <= len(x) <= max_size and len(x) < n:
            M.append(x)
            keep.append(nm)
    if not M:
        raise ValueError(
            f'No gene set has between {min_size} and {max_size} genes in the ranked list. Check'
            ' that the gene IDs of the sets match.'
        )
    es = np.array([_es(x[None], r, n)[0] for x in M])
    size = np.array([len(x) for x in M])
    u = np.unique(size)[::-1]
    # large sets first: they take longest
    groups = [np.where(size == k)[0] for k in u]
    R = parallel.run(
        _size_group, [(r, int(k), es[g], seed, eps) for k, g in zip(u, groups)], n_jobs, progress
    )
    if R is None:
        return None
    nes, p = np.full(len(M), np.nan), np.full(len(M), np.nan)
    for g, x in zip(groups, R):
        nes[g], p[g] = np.array(x, float).T
    ok = np.where(np.isfinite(p))[0]
    lost = len(M) - len(ok)
    M, keep, es, size, nes, p = (
        [M[i] for i in ok],
        [keep[i] for i in ok],
        es[ok],
        size[ok],
        nes[ok],
        p[ok],
    )
    core, lead, rank = [], [], np.zeros(len(M), int)
    # leading edge: genes before (after) the peak of the running sum
    for i, x in enumerate(M):
        k = len(x)
        h = np.cumsum(a[x]) / a[x].sum()
        m = (x - np.arange(k)) / (n - k)
        if nes[i] > 0:
            j = int(np.argmax(h - m))
            rank[i] = x[j] + 1
            core.append(x[: j + 1])
        else:
            j = int(np.argmin(h - a[x] / a[x].sum() - m))
            rank[i] = n - x[j] + 1
            core.append(x[j:])
        t, l = len(core[-1]) / k, rank[i] / n
        lead.append(
            f'tags={round(100 * t)}%, list={round(100 * l)}%,'
            f' signal={round(100 * t * (1 - l) * n / (n - k))}%'
        )
    o = np.lexsort((p, -abs(nes)))
    cnt = np.array([len(x) for x in core])
    C = {
        'setSize': size,
        'enrichmentScore': es,
        'NES': nes,
        'pvalue': p,
        'p.adjust': benjamini_hochberg(p, np.zeros(len(p))),
        'qvalue': qvalues(p),
        'rank': rank,
        'Count': cnt,
        'GeneRatio': cnt / size,
    }
    return GSEA(
        [keep[i] for i in o],
        {k: x[o] for k, x in C.items()},
        [lead[i] for i in o],
        [core[i] for i in o],
        [M[i] for i in o],
        v,
        genes,
        symbols,
        dict(
            sets_tested=len(M),
            sets_given=len(names),
            not_estimable=lost,
            genes=n,
            min_size=min_size,
            max_size=max_size,
            seed=seed,
        ),
    )


def running_score(g, i):
    """Running enrichment score of one gene set over the ranked list."""
    n = len(g.stats)
    hit = np.zeros(n)
    x = g.members[i]
    hit[x] = abs(g.stats[x])
    inside = np.zeros(n, bool)
    inside[x] = True
    return np.cumsum(hit) / hit.sum() - np.cumsum(~inside) / (n - len(x))


def read_gmt(path):
    """Gene sets of a .gmt file: name, description, genes (tab separated)."""
    names, sets = [], []
    with open(path, encoding='utf-8-sig') as f:
        for l in f:
            q = l.rstrip('\r\n').split('\t')
            if len(q) > 2 and q[0]:
                names.append(q[0])
                sets.append({x.strip() for x in q[2:] if x.strip()})
    if not names:
        raise ValueError(
            'No gene set found. A .gmt file has one set per line: name, description, genes,'
            ' separated by tabs.'
        )
    return names, sets


def write_gsea(path, g):
    """Columns as in clusterProfiler's result table, plus symbols of the core genes."""
    c = g.columns
    with open(path, 'w', encoding='utf-8') as f:
        f.write(
            'ID\tDirection\tsetSize\tenrichmentScore\tNES\tpvalue\tp.adjust\tqvalue\trank\tCount\tGeneRatio\tleading_edge\tcore_enrichment\tcore_symbols\n'
        )
        for i, n in enumerate(g.names):
            f.write(
                '\t'.join([
                    n,
                    'activated' if c['NES'][i] > 0 else 'suppressed',
                    str(c['setSize'][i]),
                    *(
                        '%.6g' % c[k][i]
                        for k in ('enrichmentScore', 'NES', 'pvalue', 'p.adjust', 'qvalue')
                    ),
                    str(c['rank'][i]),
                    str(c['Count'][i]),
                    '%.6g' % c['GeneRatio'][i],
                    g.leading[i],
                    '/'.join(g.genes[j] for j in g.core[i]),
                    '/'.join(g.symbols[j] or g.genes[j] for j in g.core[i]),
                ])
                + '\n'
            )
    return path
