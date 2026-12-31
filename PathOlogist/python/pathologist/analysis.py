"""Find top pathways or genes: the four tests in analyzepws_gui.m, plus Kaplan-Meier (kmplot.m).

The tests take any score matrix (rows x samples).  Row labels start with the
metric: act: / con: for pathways, udp: / exp: for genes.
"""

import re
import warnings
from pathlib import Path

import numpy as np
from scipy import stats

warnings.filterwarnings("ignore", "Precision loss occurred", RuntimeWarning)

from . import parallel

EPS = np.finfo(float).eps
# rows whose values differ less than this are constant; the rest is rounding noise
FLAT = 1e-6
METRICS = {
    'act:': 'activity',
    'con:': 'consistency',
}


def two_means(x):
    """Globally optimal 1-D two-group k-means (exact, no random start)."""
    o = np.argsort(x, kind='stable')
    s = x[o]
    n = len(s)
    c = np.cumsum(s)[:-1]
    k = np.arange(1, n)
    gain = c**2 / k + (s.sum() - c) ** 2 / (n - k)
    gain[s[1:] == s[:-1]] = -np.inf  # never split tied values
    idx = np.ones(n, int)
    if n > 1 and np.isfinite(gain.max()):
        idx[o[int(np.argmax(gain)) + 1 :]] = 2
    return idx


def random_two_means(x, rng):
    """k-means++ start plus Lloyd iterations, i.e. one MATLAB kmeans(x,2) run."""
    c1 = x[rng.integers(len(x))]
    d = (x - c1) ** 2
    if d.sum() == 0:
        return np.ones(len(x), int)
    c = np.array([c1, x[rng.choice(len(x), p=d / d.sum())]])
    idx = None
    for _ in range(100):
        new = (abs(x - c[0]) > abs(x - c[1])).astype(int)
        if idx is not None and (new == idx).all():
            break
        idx = new
        for g in (0, 1):
            if (idx == g).any():
                c[g] = x[idx == g].mean()
    return idx + 1


def bonferroni(p, block):
    """Script rule: p times the number of valid tests, separately for the
    activity block and the consistency block (block = label per row)."""
    p = np.asarray(p, float)
    block = np.asarray(block)
    out = np.full(len(p), np.nan)
    for b in np.unique(block):
        k = block == b
        out[k] = np.minimum(1, p[k] * (~np.isnan(p[k])).sum())
    return out


def benjamini_hochberg(p, block):
    """False discovery rate, separately for activity and consistency."""
    p = np.asarray(p, float)
    block = np.asarray(block)
    out = np.full(len(p), np.nan)
    for b in np.unique(block):
        i = np.where((block == b) & ~np.isnan(p))[0]
        if len(i):
            o = i[np.argsort(p[i])]
            q = p[o] * len(o) / np.arange(1, len(o) + 1)
            out[o] = np.minimum(1, np.minimum.accumulate(q[::-1])[::-1])
    return out


class Result:
    """Ranked table. columns: name -> values already in rank order."""

    def __init__(self, test, labels, order, columns, header, extra=None):
        self.test, self.labels, self.order, self.columns, self.header, self.extra = (
            test,
            labels,
            order,
            columns,
            header,
            extra or {},
        )

    @property
    def names(self):
        return [self.labels[i] for i in self.order]


def _rank(p):
    return np.lexsort((np.arange(len(p)), np.where(np.isnan(p), np.inf, p)))


def fisher_exact(a, n1, k, n2):
    """Fisher's exact test (two-sided) for many 2 x 2 tables with the same groups: a of
    the n1 samples of group 1 and k of all n1 + n2 samples are on. As fisher.test in R:
    the sum of all tables that are not more likely than the one observed."""
    a, k = np.asarray(a, int), np.asarray(k, int)
    out = np.ones(len(a))
    for m in np.unique(k):
        x = np.arange(max(0, m - n2), min(m, n1) + 1)
        q = stats.hypergeom.pmf(x, n1 + n2, m, n1)
        for i in np.where(k == m)[0]:
            out[i] = min(1, q[q <= q[a[i] - x[0]] * (1 + 1e-7)].sum())
    return out


def states(A, B, cutoff):
    """Is a pathway on in more samples of one condition than of the other? A, B: scores of
    the two conditions; a sample is on (active, consistent) if its score is at or above
    the cut-off. cutoff: a number, or None for a cut-off of its own for every pathway: the
    middle of the gap between its low and its high scores (two-means over both conditions).
    state_words() tells in which condition a pathway is on."""
    D = np.hstack([A, B])
    m, n1, n2 = len(D), A.shape[1], B.shape[1]
    ok = ~np.isnan(D).any(1)
    cut = np.full(m, 0.5 if cutoff is None else float(cutoff))
    if cutoff is None:
        for i in np.where(ok)[0]:
            if np.ptp(D[i]) > FLAT:
                g = two_means(D[i])
                cut[i] = (D[i][g == 1].max() + D[i][g == 2].min()) / 2
    # a score that differs from the cut-off by rounding only is at the cut-off
    on = D >= cut[:, None] - 1e-9
    a, b = on[:, :n1].sum(1), on[:, n1:].sum(1)
    p = np.full(m, np.nan)
    p[ok] = fisher_exact(a[ok], n1, (a + b)[ok], n2)
    return dict(
        ok=ok, p=p, on1=a, on2=b, n1=n1, n2=n2, cutoff=cut
    )


def rank_sum_z(D, n1):
    """z of the rank-sum test (normal approximation, ties): positive if the first n1
    columns are higher than the others."""
    R = stats.rankdata(D, axis=1)
    n = D.shape[1]
    return (R[:, :n1].mean(1) - (n + 1) / 2) / np.sqrt((n - n1) / n1 * R.var(1, ddof=1) / n)


def binary(scores, labels, block, g1, g2, ids, names=('1', '2'), test='ttest', cutoffs=None):
    """Two-class comparison. test='ttest' (original script and manual: ttest2,
    equal variances) or 'ranksum' (paper). cutoffs: {block: cut-off}, pathways only: also
    the contingency test of states()."""
    A, B = scores[:, g1], scores[:, g2]
    p, z = np.full(len(scores), np.nan), np.full(len(scores), np.nan)
    D = np.hstack([A, B])
    n = D.shape[1]
    with np.errstate(all='ignore'):
        ok = np.where(~np.isnan(D).any(1) & (np.ptp(D, 1) > FLAT))[0]
    if len(ok) and test == 'ttest':
        with np.errstate(all='ignore'):
            z[ok], p[ok] = stats.ttest_ind(A[ok], B[ok], axis=1)
    elif len(ok):
        z[ok] = rank_sum_z(D[ok], A.shape[1])
        exact = (
            np.zeros(len(ok), bool)
            if n >= 20 or min(A.shape[1], B.shape[1]) >= 10
            else (np.diff(np.sort(D[ok], 1), axis=1) > 0).all(1)
        )
        for e, how in ((True, 'exact'), (False, 'asymptotic')):
            k = ok[exact == e]
            if len(k):
                p[k] = stats.mannwhitneyu(
                    A[k], B[k], alternative='two-sided', use_continuity=True, method=how, axis=1
                ).pvalue
    q = bonferroni(p, block)
    o = _rank(p)
    ids = np.asarray(ids, object)
    head = [['Class:' + names[0], *ids[g1]], ['Class:' + names[1], *ids[g2]]]
    data = np.hstack([A, B])
    group = np.r_[np.ones(A.shape[1], int), np.full(B.shape[1], 2)]
    columns = {
        'P_value': p,
        'P_Bonferroni': q,
        'Adj_P_BH': benjamini_hochberg(p, block),
        'Mean_group1': A.mean(1),
        'Mean_group2': B.mean(1),
        'Statistic': z,
    }
    extra = dict(data=data, group=group, group_names=names)
    if cutoffs:
        block = np.asarray(block)
        S = [(block == k, states(A[block == k], B[block == k], c)) for k, c in cutoffs.items()]
        s = {}
        for v in S[0][1]:
            if np.ndim(S[0][1][v]):
                s[v] = np.zeros(len(p), S[0][1][v].dtype)
                for k, q in S:
                    s[v][k] = q[v]
        columns['State_P'] = s['p']
        columns['State_adj_P_BH'] = benjamini_hochberg(s['p'], block)
        s['n1'], s['n2'] = A.shape[1], B.shape[1]
        extra['states'] = s
    return Result('binary', labels, o, {n: v[o] for n, v in columns.items()}, head, extra)


# state of a pathway in the first condition compared with the second
STATES = {'act:': ('Active', 'Inactive'), 'con:': ('Consistent', 'Inconsistent')}
NOT = 'not significant'
SIGNIFICANT = 0.05  # limit of the adjusted p value of the contingency test
PATHWAY_COLUMNS = {
    'P_value': 'p_value',
    'Adj_P_BH': 'p_adj_BH',
    'State_P': 'State_p_value',
    'State_adj_P_BH': 'State_p_adj_BH',
}
SURVIVAL_COLUMNS = {
    'P_logrank': 'p_logrank',
    'Adj_P_logrank_BH': 'p_adj_logrank_BH',
    'P_Cox': 'p_Cox',
    'Adj_P_Cox_BH': 'p_adj_Cox_BH',
    'Hazard_ratio': 'Hazard_ratio',
    'HR_CI95_low': 'HR_CI95_low',
    'HR_CI95_high': 'HR_CI95_high',
    'HR_per_SD': 'HR_per_SD',
}


def state_words(res):
    """State of the first condition compared with the second, in the order of the ranking:
    'Active' (or 'Consistent') if significantly more of its samples are active than in the
    second condition, 'Inactive' (or 'Inconsistent') if significantly fewer are;
    significant means State_p_adj_BH < 0.05, otherwise 'not significant'."""
    s, q = res.extra['states'], res.columns['State_adj_P_BH']
    out = []
    for r, i in enumerate(res.order):
        on, off = STATES[res.labels[i][:4]]
        if not s['ok'][i]:
            out.append('NA')
        elif not q[r] < SIGNIFICANT:
            out.append(NOT)
        else:
            out.append(on if s['on1'][i] * s['n2'] > s['on2'][i] * s['n1'] else off)
    return out


def _word(t):
    """Name of a condition as part of a column name."""
    return re.sub(r'\W+', '_', str(t)).strip('_')


def _groups(res):
    x, y = (_word(n) for n in res.extra['group_names'])
    return (x + '_1', y + '_2') if x == y else (x, y)


def result_table(res, metric=None, category=None):
    """Column names and rows of a test, best first.

    Metric (activity or consistency), pathway, category. Two conditions: score of each
    condition, p value, adjusted p value, then p value, adjusted p value and result (state)
    of the contingency test. Other tests: mean score, statistics.

    metric: only 'act:' or 'con:'; category: function name -> category of the pathway."""
    c, D = res.columns, res.extra['data']
    n = len(res.order)
    none = np.full(n, np.nan)
    with np.errstate(all='ignore'):
        mean = D.mean(1)[res.order]
    col = {}
    head = ['Metric', 'Pathway_name', 'Pathway_category']
    if res.test == 'binary':
        x, y = _groups(res)
        col[f'Score_{x}'], col[f'Score_{y}'] = c['Mean_group1'], c['Mean_group2']
    else:
        col['Score'] = mean
    if res.test == 'correlation':
        col['rho'] = c['Rho']
    use = {k: v for k, v in PATHWAY_COLUMNS.items() if k in c}
    use = SURVIVAL_COLUMNS if res.test == 'survival' else use
    col |= {v: c.get(k, none) for k, v in use.items()}
    word = state_words(res) if 'states' in res.extra else None
    rows = []
    for r, i in enumerate(res.order):
        m, name = res.labels[i][:4], res.labels[i][4:]
        if metric and m != metric:
            continue
        rows.append([
            METRICS[m],
            name,
            category(name) if category else 'NA',
            *(float(v[r]) for v in col.values()),
            *([word[r]] if word else []),
        ])
    return [*head, *col, *(['Pathway_state'] if word else [])], rows


def count_table(res):
    """The 2 x 2 table behind the state of every pathway: the cut-off, and in each condition
    the samples at or above it (active or consistent) and below it."""
    s = res.extra['states']
    x, y = _groups(res)
    head = ['Metric', 'Pathway_name', 'Cutoff']
    head += [f'{w}_{g}' for g in (x, y) for w in ('Samples_at_or_above', 'Samples_below')]
    rows = []
    for i in res.order:
        a, b = int(s['on1'][i]), int(s['on2'][i])
        ok = s['ok'][i]
        rows.append([
            METRICS[res.labels[i][:4]],
            res.labels[i][4:],
            float(s['cutoff'][i]) if ok else np.nan,
            *((a, s['n1'] - a, b, s['n2'] - b) if ok else ['NA'] * 4),
        ])
    return head, rows


def write_table(path, head, rows):
    """Tab-delimited text. Empty cells and missing numbers are NA."""
    p = {i for i, h in enumerate(head) if re.match(r'(State_)?p_', h)}
    cell = lambda i, v: (
        (v or 'NA')
        if isinstance(v, str)
        else 'NA' if v != v
        else '%d' % v if isinstance(v, (int, np.integer))
        else ('%.4e' if i in p else '%.6g') % v
    )
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(head) + '\n')
        f.writelines('\t'.join(cell(i, v) for i, v in enumerate(r)) + '\n' for r in rows)


def correlation(scores, labels, block, values, keep, ids):
    """Pearson correlation with a continuous sample value (t distribution p)."""
    v = np.asarray(values, float)
    k = np.asarray(keep, bool) & ~np.isnan(v)
    D = scores[:, k]
    v = v[k]
    n = len(v)
    dv = v - v.mean()
    dd = D - D.mean(1, keepdims=True)
    with np.errstate(all='ignore'):
        r = np.clip((dd @ dv) / np.sqrt((dd**2).sum(1) * (dv**2).sum()), -1, 1)
        r[np.ptp(D, 1) <= FLAT] = np.nan
        t = r * np.sqrt((n - 2) / (1 - r**2))
        p = 2 * stats.t.sf(abs(t), n - 2)
    q = bonferroni(p, block)
    o = _rank(p)
    ids = np.asarray(ids, object)[k]
    return Result(
        'correlation',
        labels,
        o,
        {
            'P_value': p[o],
            'P_Bonferroni': q[o],
            'Adj_P_BH': benjamini_hochberg(p, block)[o],
            'Rho': r[o],
        },
        [['SampleNames', *ids], ['Value', *v]],
        dict(data=D, values=v),
    )


def logrank(t1, c1, t2, c2, yates=False):
    """Two-group log-rank test. censor: 1 = censored, 0 = event (kmplot rule).
    yates=True uses |O-E| - 0.5 as in Cardillo's File Exchange logrank.m."""
    t = np.r_[t1, t2]
    ev = np.r_[c1, c2] == 0
    g = np.r_[np.ones(len(t1), bool), np.zeros(len(t2), bool)]
    U = V = 0.0
    for s in np.unique(t[ev]):
        risk = t >= s
        n = risk.sum()
        n1 = (risk & g).sum()
        d = (ev & (t == s)).sum()
        d1 = (ev & g & (t == s)).sum()
        U += d1 - n1 * d / n
        if n > 1:
            V += n1 * (n - n1) * d * (n - d) / (n**2 * (n - 1))
    if V <= 0:
        return np.nan, np.nan
    z = abs((abs(U) - (0.5 if yates else 0)) / np.sqrt(V))
    return 2 * stats.norm.sf(z), np.sign(U) * z


def coxph(x, t, censor):
    """One-covariate Cox model, Breslow ties (the coxphfit default).
    Returns beta, se, Wald p."""
    x = np.asarray(x, float)
    o = np.argsort(-np.asarray(t, float), kind='stable')
    T = np.asarray(t, float)[o]
    x = x[o]
    ev = np.asarray(censor)[o] == 0
    mu = x.mean()
    sd = x.std()
    if sd < 1e-12 or not ev.any():
        return np.nan, np.nan, np.nan
    z = (x - mu) / sd
    last = np.searchsorted(-T, -T, side='right') - 1
    b = 0.0

    def parts(b):
        w = np.exp(b * z - (b * z).max())
        s0, s1, s2 = np.cumsum(w)[last], np.cumsum(w * z)[last], np.cumsum(w * z * z)[last]
        ll = (b * z[ev]).sum() - (np.log(s0[ev]) + (b * z).max()).sum()
        return ll, (z[ev] - s1[ev] / s0[ev]).sum(), (s2[ev] / s0[ev] - (s1[ev] / s0[ev]) ** 2).sum()

    ll, u, h = parts(b)
    for _ in range(100):
        if h <= 1e-12:
            return np.nan, np.nan, np.nan
        step = u / h
        new = parts(b + step)
        while new[0] < ll - 1e-10 and abs(step) > 1e-12:
            step /= 2
            new = parts(b + step)
        b += step
        done = abs(step) < 1e-9
        ll, u, h = new
        if done or abs(b) > 50:
            break
    if abs(b) > 50:
        return np.nan, np.nan, np.nan
    se = 1 / np.sqrt(h)
    return b / sd, se / sd, 2 * stats.norm.sf(abs(b / se))


def _logrank_rows(high, t, c):
    """logrank() for many two-group splits of the same samples (rows of `high`)."""
    ev = c == 0
    U = np.zeros(len(high))
    V = U.copy()
    H = high.astype(float)
    for s in np.unique(t[ev]):
        risk, at = t >= s, ev & (t == s)
        n, d = risk.sum(), at.sum()
        n1 = H[:, risk].sum(1)
        U += H[:, at].sum(1) - n1 * d / n
        if n > 1:
            V += n1 * (n - n1) * d * (n - d) / (n**2 * (n - 1))
    with np.errstate(all='ignore'):
        return np.where(V > 0, 2 * stats.norm.sf(abs(U) / np.sqrt(V)), np.nan)


def _coxph_rows(X, t, c):
    """coxph() for many covariates (rows of X) on the same samples."""
    m = len(X)
    out = np.full((3, m), np.nan)
    o = np.argsort(-t, kind='stable')
    T = t[o]
    X = X[:, o]
    ev = c[o] == 0
    sd = X.std(1)
    if not ev.any():
        return out
    last = np.searchsorted(-T, -T, side='right') - 1
    e = last[ev]
    live = np.where(sd >= 1e-12)[0]
    Z = (X[live] - X[live].mean(1, keepdims=True)) / sd[live, None]
    b = np.zeros(len(live))
    dead = np.zeros(len(live), bool)

    def parts(b, Z):
        q = b[:, None] * Z
        top = q.max(1, keepdims=True)
        w = np.exp(q - top)
        s0, s1, s2 = (np.cumsum(v, 1)[:, e] for v in (w, w * Z, w * Z * Z))
        r = s1 / s0
        return (
            q[:, ev].sum(1) - (np.log(s0) + top).sum(1),
            (Z[:, ev] - r).sum(1),
            (s2 / s0 - r**2).sum(1),
        )

    ll, u, h = parts(b, Z)
    go = np.ones(len(live), bool)
    with np.errstate(all='ignore'):
        for _ in range(100):
            dead |= go & (h <= 1e-12)
            go &= ~dead
            k = np.where(go)[0]
            if len(k) == 0:
                break
            step = u[k] / h[k]
            L, G, H = parts(b[k] + step, Z[k])
            while True:
                w = np.where((L < ll[k] - 1e-10) & (abs(step) > 1e-12))[0]
                if len(w) == 0:
                    break
                step[w] /= 2
                L[w], G[w], H[w] = parts(b[k[w]] + step[w], Z[k[w]])
            b[k] += step
            ll[k], u[k], h[k] = L, G, H
            go[k[(abs(step) < 1e-9) | (abs(b[k]) > 50)]] = False
        good = ~dead & (abs(b) <= 50)
        se = 1 / np.sqrt(h)
        j = live[good]
        out[0, j], out[1, j], out[2, j] = (
            b[good] / sd[j],
            se[good] / sd[j],
            2 * stats.norm.sf(abs(b[good] / se[good])),
        )
    return out


def _survival_block(args):
    D, t, c, min_group, seed, start = args
    m, n = D.shape
    G = np.zeros((m, n), np.int8)
    ok = ~np.isnan(D).any(1)
    ok &= np.where(ok, D.max(1) - D.min(1) > FLAT, False)
    for i in np.where(ok)[0]:
        g = (
            two_means(D[i])
            if seed is None
            else random_two_means(D[i], np.random.default_rng([seed, start + i]))
        )
        k = (g == 1).sum()
        if min(k, n - k) >= min_group:
            # 1 = high scores, 2 = low
            G[i] = np.where(g == (1 if D[i][g == 1].mean() >= D[i][g == 2].mean() else 2), 1, 2)
    p1, b, se, p2 = (np.full(m, np.nan) for _ in range(4))
    r = np.where(G[:, 0] > 0)[0]
    if len(r):
        p1[r] = _logrank_rows(G[r] == 1, t, c)
        b[r], se[r], p2[r] = _coxph_rows(D[r], t, c)
    return G, p1, b, se, p2


def survival(
    scores,
    labels,
    block,
    time,
    censor,
    keep,
    ids,
    min_group=5,
    seed=None,
    n_jobs=None,
    progress=None,
):
    """Two-group split per row, then log-rank and Cox tests (in parallel).

    seed=None gives the exact two-means split (reproducible); an integer gives
    a random start per row (the 'reset Random number' box).
    """
    t = np.asarray(time, float)
    c = np.asarray(censor, float)
    k = np.asarray(keep, bool) & ~np.isnan(t) & ~np.isnan(c)
    t, c, D = t[k], (c[k] != 0).astype(int), scores[:, k]
    if len(t) < 2 * min_group or not (c == 0).any():
        raise ValueError('Too few samples with survival data, or no event among them.')
    R = parallel.run(
        _survival_block,
        [(D[a:b], t, c, min_group, seed, a) for a, b in parallel.chunks(len(D), n_jobs, 500, 4000)],
        n_jobs,
        progress,
    )
    if R is None:
        return None
    G, p1, b, se, p2 = (np.concatenate(q) for q in zip(*R))
    with np.errstate(all='ignore'):
        hr, lo, hi, hs = (
            np.exp(b),
            np.exp(b - 1.96 * se),
            np.exp(b + 1.96 * se),
            np.exp(b * D.std(1, ddof=1)),
        )
    o = _rank(p1)
    ids = np.asarray(ids, object)[k]
    cols = {
        'P_logrank': p1,
        'P_logrank_Bonferroni': bonferroni(p1, block),
        'Adj_P_logrank_BH': benjamini_hochberg(p1, block),
        'P_Cox': p2,
        'P_Cox_Bonferroni': bonferroni(p2, block),
        'Adj_P_Cox_BH': benjamini_hochberg(p2, block),
        'Hazard_ratio': hr,
        'HR_CI95_low': lo,
        'HR_CI95_high': hi,
        'HR_per_SD': hs,
    }
    return Result(
        'survival',
        labels,
        o,
        {n: v[o] for n, v in cols.items()},
        [['SampleNames', *ids], ['Survival', *t], ['Censor', *c]],
        dict(data=D, time=t, censor=c, groups=G),
    )


def write_result(path, res, category=None):
    """Two tab-delimited files: result_table() and <name>_samples.txt with the samples used."""
    path = Path(path)
    write_table(path, *result_table(res, None, category))
    side = path.with_name(path.stem + '_samples.txt')
    h = res.header
    with open(side, 'w', encoding='utf-8') as f:
        if res.test == 'binary':
            f.write('Sample\tGroup\n')
            f.writelines(f'{s}\t{r[0][6:]}\n' for r in h for s in r[1:])
        else:
            f.write('\t'.join(['Sample', *(r[0] for r in h[1:])]) + '\n')
            f.writelines(
                '\t'.join(str(x) if isinstance(x, str) else '%g' % x for x in c) + '\n'
                for c in zip(*(r[1:] for r in h))
            )
    return [path, side]


def kaplan_meier(time, censor, alpha=0.05):
    """kmplot tables: step times, survival, Greenwood band, median, censor marks."""
    t = np.asarray(time, float)
    ev = np.asarray(censor) == 0
    T, S, V = [0.0], [1.0], [0.0]
    for s in np.unique(t):
        n = (t >= s).sum()
        d = (ev & (t == s)).sum()
        T.append(s)
        S.append(S[-1] * (1 - d / n))
        V.append(V[-1] + (d / (n * (n - d)) if n > d else np.inf if d else 0))
    T, S, V = map(np.array, (T, S, V))
    with np.errstate(invalid='ignore'):
        se = np.nan_to_num(S * np.sqrt(V), nan=0.0, posinf=0.0)
        z = stats.norm.isf(alpha / 2)
    below = np.where(S < 0.5)[0]
    med = np.nan
    if (S == 0.5).any():
        med = T[S == 0.5][0]
    elif len(below):  # linear interpolation, as in kmplot
        j = below[0]
        med = T[j - 1] + (S[j - 1] - 0.5) / (S[j - 1] - S[j]) * (T[j] - T[j - 1])
    ct = np.sort(t[~ev])
    cs = np.array([S[T <= x][-1] for x in ct])
    return dict(
        t=T,
        s=S,
        lower=np.maximum(0, S - z * se),
        upper=np.minimum(1, S + z * se),
        median=med,
        censor_t=ct,
        censor_s=cs,
    )


def difference_correlation(gi50, data, pathways):
    """pw_corr.m: rank pathways by correlation of a response with score changes
    between time blocks.  data: arrays of shape pathways x 180 (three blocks of
    60 samples: baseline, time 1, time 2).  Returns {(set, contrast): rows}."""
    g = np.asarray(gi50, float)
    k = len(g)
    out = {}
    for i, X in enumerate(data):
        base = X[:, :k]
        for j in (1, 2):
            L = X[:, j * k : (j + 1) * k] - base
            r = correlation(L, list(pathways), np.zeros(len(L)), g, np.ones(k, bool), range(k))
            out[i, j] = [
                (r.labels[q], r.columns['Rho'][n], r.columns['P_value'][n], L[q])
                for n, q in enumerate(r.order)
            ]
    return out
